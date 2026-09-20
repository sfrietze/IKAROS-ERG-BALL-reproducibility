#!/usr/bin/env python3

import gzip
import json
import math
from pathlib import Path

project_dir = Path(__file__).resolve().parents[2]

input_file = (
    project_dir
    / "output/figure6/matrix/Figure6CD_matrix.mat.gz"
)

output_file = (
    project_dir
    / "output/figure6/matrix/Figure6CD_matrix_H3K9me3x100.mat.gz"
)

scale_factor = 100.0
target_samples = {"H3K9me3_CON", "H3K9me3_IK1"}

if not input_file.exists():
    raise FileNotFoundError(f"Missing matrix: {input_file}")

with gzip.open(input_file, "rt") as source:
    header_line = source.readline()

    if not header_line.startswith("@"):
        raise ValueError("The input is not a valid deepTools matrix.")

    header = json.loads(header_line[1:])

    sample_labels = header["sample_labels"]
    sample_boundaries = header["sample_boundaries"]

    missing = target_samples.difference(sample_labels)

    if missing:
        raise ValueError(
            "Missing target samples: " + ", ".join(sorted(missing))
        )

    target_ranges = []

    for index, sample in enumerate(sample_labels):
        if sample in target_samples:
            target_ranges.append(
                (
                    sample_boundaries[index],
                    sample_boundaries[index + 1]
                )
            )

    with gzip.open(output_file, "wt") as destination:
        destination.write(header_line)

        for line in source:
            fields = line.rstrip("\n").split("\t")

            metadata = fields[:6]
            values = fields[6:]

            for start, end in target_ranges:
                for value_index in range(start, end):
                    value = values[value_index]

                    if value.lower() == "nan":
                        continue

                    numeric_value = float(value)

                    if math.isfinite(numeric_value):
                        values[value_index] = str(
                            numeric_value * scale_factor
                        )

            destination.write(
                "\t".join(metadata + values) + "\n"
            )

print(f"Input:  {input_file}")
print(f"Output: {output_file}")
print("Scaled samples: H3K9me3_CON, H3K9me3_IK1")
print(f"Scale factor: {scale_factor:g}")
