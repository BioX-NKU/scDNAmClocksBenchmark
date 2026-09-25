#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Binarize single-cell Bismark coverage files for sensitivity analysis.

Binarization rule:
    methylation < 0.5  -> 0
    methylation = 0.5  -> discard
    methylation > 0.5  -> 1

For retained CpGs, the original total read depth is preserved:
    binary 0:
        Meth% = 0
        methylated reads = 0
        unmethylated reads = original total coverage

    binary 1:
        Meth% = 100
        methylated reads = original total coverage
        unmethylated reads = 0

This script is intended for the optional binarized-input sensitivity analysis
and is not part of the primary benchmark preprocessing workflow.
"""

import argparse
import gzip
import math
import sys
from pathlib import Path


def open_text(path, mode="rt"):
    """Open plain-text or gzip-compressed coverage files."""
    path = str(path)
    if path.endswith(".gz"):
        return gzip.open(path, mode)
    return open(path, mode)


def open_output(path):
    """Open output using gzip when the filename ends with .gz."""
    path = str(path)
    if path.endswith(".gz"):
        return gzip.open(path, "wt")
    return open(path, "wt")


def binarize_cov_file(input_file, output_file):
    """Binarize one Bismark coverage file while preserving total read depth."""

    n_total = 0
    n_zero = 0
    n_one = 0
    n_half_removed = 0
    n_invalid = 0

    with open_text(input_file, "rt") as fin, open_output(output_file) as fout:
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
                meth_percent = float(fields[3])
                methylated_reads = int(float(fields[4]))
                unmethylated_reads = int(float(fields[5]))
            except ValueError:
                n_invalid += 1
                continue

            # Standard Bismark coverage files store methylation as 0-100.
            meth_level = meth_percent / 100.0

            # scAge-style handling of exactly 0.5.
            if math.isclose(
                meth_level,
                0.5,
                rel_tol=0.0,
                abs_tol=1e-12,
            ):
                n_half_removed += 1
                continue

            total_depth = methylated_reads + unmethylated_reads

            if meth_level < 0.5:
                fields[3] = "0"
                fields[4] = "0"
                fields[5] = str(total_depth)
                n_zero += 1
            else:
                fields[3] = "100"
                fields[4] = str(total_depth)
                fields[5] = "0"
                n_one += 1

            fout.write("\t".join(fields) + "\n")

    return {
        "total": n_total,
        "zero": n_zero,
        "one": n_one,
        "half_removed": n_half_removed,
        "invalid": n_invalid,
    }


def find_cov_files(input_dir):
    """Return sorted .cov and .cov.gz files from the input directory."""
    input_dir = Path(input_dir)

    files = [
        p
        for p in input_dir.iterdir()
        if p.is_file() and (p.name.endswith(".cov") or p.name.endswith(".cov.gz"))
    ]

    return sorted(files, key=lambda p: p.name)


def parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "Binarize Bismark .cov/.cov.gz files using the scAge-style rule "
            "(<0.5 -> 0, =0.5 -> discard, >0.5 -> 1) while preserving "
            "the original total read depth."
        )
    )

    parser.add_argument(
        "--input",
        "-i",
        required=True,
        help="Directory containing input .cov or .cov.gz files.",
    )

    parser.add_argument(
        "--output",
        "-o",
        required=True,
        help="Directory in which to save binarized coverage files.",
    )

    return parser.parse_args()


def main():
    args = parse_args()

    input_dir = Path(args.input)
    output_dir = Path(args.output)

    if not input_dir.is_dir():
        print(f"[Error] Input directory does not exist: {input_dir}")
        sys.exit(1)

    output_dir.mkdir(parents=True, exist_ok=True)

    files = find_cov_files(input_dir)

    print("Input directory:", input_dir)
    print("Output directory:", output_dir)
    print("Number of input files:", len(files))

    if len(files) == 0:
        print("[Error] No .cov or .cov.gz files found.")
        sys.exit(1)

    summary = []

    for i, input_file in enumerate(files, start=1):
        output_file = output_dir / input_file.name

        stats = binarize_cov_file(
            input_file=input_file,
            output_file=output_file,
        )

        stats["file"] = input_file.name
        summary.append(stats)

        print(
            f"[{i:02d}/{len(files):02d}] "
            f"{input_file.name} | "
            f"total={stats['total']:,} | "
            f"0={stats['zero']:,} | "
            f"1={stats['one']:,} | "
            f"50%-removed={stats['half_removed']:,} | "
            f"invalid={stats['invalid']:,}"
        )

    total_sites = sum(x["total"] for x in summary)
    total_zero = sum(x["zero"] for x in summary)
    total_one = sum(x["one"] for x in summary)
    total_half = sum(x["half_removed"] for x in summary)
    total_invalid = sum(x["invalid"] for x in summary)

    print("\n" + "=" * 70)
    print("Binarization finished.")
    print("Cells:", len(summary))
    print("Total input CpGs:", f"{total_sites:,}")
    print("Binary 0:", f"{total_zero:,}")
    print("Binary 1:", f"{total_one:,}")
    print("Exactly 50% removed:", f"{total_half:,}")
    print("Invalid rows:", f"{total_invalid:,}")
    print("Output:", output_dir)
    print("=" * 70)


if __name__ == "__main__":
    main()
