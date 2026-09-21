inputRoot = getDirectory("Choose folder containing PLA CZI images");
outputRoot = getDirectory("Choose output folder for PLA CSV files");

setBatchMode(true);

File.saveString(
    "source_path\timage_id\tstatus\tn_cells\n",
    outputRoot + "PLA_batch_log.tsv"
);

processFolder(inputRoot);

setBatchMode(false);
print("PLA batch quantification complete.");

function processFolder(folder) {
    items = getFileList(folder);

    for (i = 0; i < items.length; i++) {
        path = folder + items[i];

        if (File.isDirectory(path)) {
            processFolder(path);
        } else if (endsWith(toLowerCase(items[i]), ".czi")) {
            processImage(path);
        }
    }
}

function processImage(path) {
    roiManager("Reset");

    if (isOpen("Results")) {
        selectWindow("Results");
        run("Close");
    }

    relativePath = replace(path, inputRoot, "");
    imageID = replace(relativePath, "/", "__");
    imageID = replace(imageID, ".czi", "");
    imageID = replace(imageID, " ", "_");

    outputFile = outputRoot + imageID + ".csv";

    run(
        "Bio-Formats Importer",
        "open=[" + path + "] autoscale color_mode=Default view=Hyperstack stack_order=XYCZT"
    );

    originalTitle = getTitle();

    run("Split Channels");

    dapiTitle = "C1-" + originalTitle;
    plaTitle = "C2-" + originalTitle;

    if (!isOpen(dapiTitle) || !isOpen(plaTitle)) {
        File.append(
            path + "\t" + imageID + "\tCHANNEL_ERROR\t0\n",
            outputRoot + "PLA_batch_log.tsv"
        );
        closeAllImages();
        return;
    }

    selectWindow(dapiTitle);
    run("Duplicate...", "title=DAPI_mask");
    run("8-bit");
    run("Subtract Background...", "rolling=50");
    setAutoThreshold("Otsu dark");
    run("Convert to Mask");
    run("Watershed");

    run(
        "Analyze Particles...",
        "size=50-Infinity circularity=0.20-1.00 show=Nothing exclude add"
    );

    nCells = roiManager("count");

    if (nCells == 0) {
        File.append(
            path + "\t" + imageID + "\tNO_ROIS\t0\n",
            outputRoot + "PLA_batch_log.tsv"
        );
        closeAllImages();
        return;
    }

    selectWindow(plaTitle);

    run(
        "Set Measurements...",
        "area mean integrated redirect=None decimal=3"
    );

    indexes = newArray(nCells);

    for (j = 0; j < nCells; j++) {
        indexes[j] = j;
    }

    roiManager("Select", indexes);
    roiManager("Measure");

    for (j = 0; j < nResults; j++) {
        setResult("Image_ID", j, imageID);
        setResult("Source_Path", j, path);
        setResult("Cell_ID", j, j + 1);
    }

    updateResults();
    saveAs("Results", outputFile);

    File.append(
        path + "\t" + imageID + "\tOK\t" + nCells + "\n",
        outputRoot + "PLA_batch_log.tsv"
    );

    closeAllImages();
    roiManager("Reset");

    if (isOpen("Results")) {
        selectWindow("Results");
        run("Close");
    }
}

function closeAllImages() {
    while (nImages > 0) {
        selectImage(nImages);
        close();
    }
}
