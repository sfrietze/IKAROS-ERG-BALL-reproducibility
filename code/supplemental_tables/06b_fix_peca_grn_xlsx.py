#!/usr/bin/env python3

from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
from xml.etree import ElementTree as ET
import re
import sys

src = Path(
    sys.argv[1] if len(sys.argv) > 1 else
    "output/supplemental_tables/Table_S6_PECA_GRN.xlsx"
)
tmp = src.with_name(src.stem + ".tmp.xlsx")

with ZipFile(src, "r") as zin:
    names = zin.namelist()

    if any(name.startswith("xl/drawings/") for name in names):
        raise RuntimeError("Workbook contains real drawings; repair stopped.")

    with ZipFile(tmp, "w", ZIP_DEFLATED) as zout:
        for info in zin.infolist():
            data = zin.read(info.filename)

            if re.fullmatch(
                r"xl/worksheets/sheet\d+\.xml",
                info.filename
            ):
                data = re.sub(
                    rb"<drawing\b[^>]*/>",
                    b"",
                    data
                )
                data = re.sub(
                    rb"<legacyDrawing\b[^>]*/>",
                    b"",
                    data
                )

            elif re.fullmatch(
                r"xl/worksheets/_rels/sheet\d+\.xml\.rels",
                info.filename
            ):
                root = ET.fromstring(data)

                for relationship in list(root):
                    rel_type = relationship.attrib.get("Type", "")

                    if (
                        rel_type.endswith("/drawing") or
                        rel_type.endswith("/vmlDrawing")
                    ):
                        root.remove(relationship)

                data = ET.tostring(
                    root,
                    encoding="utf-8",
                    xml_declaration=True
                )

            zout.writestr(info, data)

with ZipFile(tmp, "r") as repaired:
    if repaired.testzip() is not None:
        raise RuntimeError("Repaired workbook failed ZIP validation.")

tmp.replace(src)

print("Repaired:", src)
