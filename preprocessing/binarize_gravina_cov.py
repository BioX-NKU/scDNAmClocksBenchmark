#!/usr/bin/env python3

import os
import gzip
import glob
import math


# ============================================================
# 1. Paths
# ============================================================

INPUT_DIR = "/data/hly/综述/Agemodel/scAge/sc_data_raw"
OUTPUT_DIR = "/data/hly/综述/Agemodel/scAge/sc_data_binary"

os.makedirs(
    OUTPUT_DIR,
    exist_ok=True
)


# ============================================================
# 2. Binarization rule
#    Strictly follow the scAge-style rule:
#
#       methylation < 0.5  -> 0
#       methylation = 0.5  -> discard
#       methylation > 0.5  -> 1
#
# Bismark coverage column 4 is normally 0-100.
#
# To make the resulting .cov.gz internally consistent:
#
#       binary 0:
#           Meth% = 0
#           methylated reads = 0
#           unmethylated reads = original total coverage
#
#       binary 1:
#           Meth% = 100
#           methylated reads = original total coverage
#           unmethylated reads = 0
#
# Total coverage is therefore preserved.
# ============================================================


def open_text(path, mode="rt"):
    if path.endswith(".gz"):
        return gzip.open(path, mode)
    return open(path, mode)


def binarize_cov_file(
    input_file,
    output_file
):

    n_total = 0
    n_zero = 0
    n_one = 0
    n_half_removed = 0
    n_invalid = 0

    with open_text(
        input_file,
        "rt"
    ) as fin, gzip.open(
        output_file,
        "wt"
    ) as fout:

        for line in fin:

            line = line.rstrip("\n")

            if not line:
                continue

            fields = line.split("\t")

            # Standard Bismark coverage format:
            # chr, start, end, methylation%, meth_count, unmeth_count
            if len(fields) < 6:
                n_invalid += 1
                continue

            n_total += 1

            try:
                meth_percent = float(
                    fields[3]
                )

                methylated_reads = int(
                    float(fields[4])
                )

                unmethylated_reads = int(
                    float(fields[5])
                )

            except ValueError:
                n_invalid += 1
                continue

            # Convert from percentage to proportion
            meth_level = (
                meth_percent / 100.0
            )

            # --------------------------------------------
            # scAge-style handling of exactly 0.5
            # --------------------------------------------
            if math.isclose(
                meth_level,
                0.5,
                rel_tol=0.0,
                abs_tol=1e-12
            ):
                n_half_removed += 1
                continue

            total_depth = (
                methylated_reads
                + unmethylated_reads
            )

            # --------------------------------------------
            # < 0.5 -> unmethylated
            # --------------------------------------------
            if meth_level < 0.5:

                fields[3] = "0"
                fields[4] = "0"
                fields[5] = str(
                    total_depth
                )

                n_zero += 1

            # --------------------------------------------
            # > 0.5 -> methylated
            # --------------------------------------------
            else:

                fields[3] = "100"
                fields[4] = str(
                    total_depth
                )
                fields[5] = "0"

                n_one += 1

            fout.write(
                "\t".join(fields)
                + "\n"
            )

    return {
        "total": n_total,
        "zero": n_zero,
        "one": n_one,
        "half_removed": n_half_removed,
        "invalid": n_invalid
    }


# ============================================================
# 3. Find all Gravina coverage files
# ============================================================

files = sorted(
    glob.glob(
        os.path.join(
            INPUT_DIR,
            "*.cov.gz"
        )
    )
)

print(
    "Input directory:",
    INPUT_DIR
)

print(
    "Output directory:",
    OUTPUT_DIR
)

print(
    "Number of input files:",
    len(files)
)


if len(files) == 0:
    raise RuntimeError(
        "No .cov.gz files found."
    )


# ============================================================
# 4. Process every cell
# ============================================================

summary = []

for i, input_file in enumerate(
    files,
    start=1
):

    basename = os.path.basename(
        input_file
    )

    output_file = os.path.join(
        OUTPUT_DIR,
        basename
    )

    stats = binarize_cov_file(
        input_file,
        output_file
    )

    stats["file"] = basename
    summary.append(stats)

    print(
        f"[{i:02d}/{len(files):02d}] "
        f"{basename} | "
        f"total={stats['total']:,} | "
        f"0={stats['zero']:,} | "
        f"1={stats['one']:,} | "
        f"50%-removed={stats['half_removed']:,} | "
        f"invalid={stats['invalid']:,}"
    )


# ============================================================
# 5. Global summary
# ============================================================

total_sites = sum(
    x["total"]
    for x in summary
)

total_zero = sum(
    x["zero"]
    for x in summary
)

total_one = sum(
    x["one"]
    for x in summary
)

total_half = sum(
    x["half_removed"]
    for x in summary
)

total_invalid = sum(
    x["invalid"]
    for x in summary
)


print("\n" + "=" * 70)

print("Binarization finished.")

print(
    "Cells:",
    len(summary)
)

print(
    "Total input CpGs:",
    f"{total_sites:,}"
)

print(
    "Binary 0:",
    f"{total_zero:,}"
)

print(
    "Binary 1:",
    f"{total_one:,}"
)

print(
    "Exactly 50% removed:",
    f"{total_half:,}"
)

print(
    "Invalid rows:",
    f"{total_invalid:,}"
)

print(
    "Output:",
    OUTPUT_DIR
)

print("=" * 70)