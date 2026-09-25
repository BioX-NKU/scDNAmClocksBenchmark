#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Methylation Data Preprocessing Script for estiMAge

This script merges single-cell methylation coverage files (.cov.gz)
into a unified methylation matrix for estiMAge.

Input:
    A directory containing Bismark-style .cov.gz files.

Output:
    estiMAge_{dataset}.csv

The output matrix contains:
    - Rows: CpG sites
    - Columns: individual cells
    - Missing CpG measurements are retained as NA
"""

import os
import sys
import gzip
import argparse
import pandas as pd
from tqdm import tqdm


def detect_file_format(file_path):
    """
    Detect chromosome naming format and methylation-value scale.

    Returns
    -------
    has_chr_prefix : bool
        Whether chromosome labels already contain the 'chr' prefix.

    need_divide_100 : bool
        Whether methylation values are represented as percentages (0-100)
        and therefore need to be converted to proportions (0-1).
    """

    has_chr_prefix = False
    need_divide_100 = False

    try:
        with gzip.open(file_path, "rt") as f:
            preview = pd.read_csv(
                f,
                sep="\t",
                header=None,
                dtype={0: str},
                nrows=5
            )

        if len(preview) > 0:

            # Chromosome format
            first_chr = str(preview.iloc[0, 0])
            has_chr_prefix = first_chr.startswith("chr")

            # Methylation-value scale
            if preview.shape[1] >= 4:
                max_meth = preview.iloc[:, 3].astype(float).max()
                need_divide_100 = max_meth > 1.0

    except Exception as e:
        print(
            f"[Warning] Failed to detect format for "
            f"{os.path.basename(file_path)}: {e}"
        )

        # Default assumptions for standard Bismark .cov files
        has_chr_prefix = False
        need_divide_100 = True

    return has_chr_prefix, need_divide_100


def process_single_file(
    file_path,
    has_chr_prefix,
    need_divide_100
):
    """
    Read and process one Bismark .cov.gz file.

    Returns
    -------
    pandas.DataFrame
        CpG positions as row index and one cell as the methylation column.
    """

    try:

        with gzip.open(file_path, "rt") as f:
            df = pd.read_csv(
                f,
                sep="\t",
                header=None,
                dtype={0: str}
            )

        if df.shape[1] < 6:
            raise ValueError(
                "Expected a six-column Bismark coverage file."
            )

        df = df.iloc[:, :6]

        df.columns = [
            "Chromosome",
            "Start",
            "End",
            "Meth_Pct",
            "C_meth",
            "C_unmeth"
        ]

        # ------------------------------------------
        # Construct CpG position ID
        # ------------------------------------------
        if has_chr_prefix:
            df["Position"] = (
                df["Chromosome"].astype(str)
                + "_"
                + df["Start"].astype(str)
            )
        else:
            df["Position"] = (
                "chr"
                + df["Chromosome"].astype(str)
                + "_"
                + df["Start"].astype(str)
            )

        # ------------------------------------------
        # Convert methylation values to 0-1
        # ------------------------------------------
        df["Meth_Pct"] = pd.to_numeric(
            df["Meth_Pct"],
            errors="coerce"
        )

        if need_divide_100:
            df["Meth_Pct"] = df["Meth_Pct"] / 100.0

        # ------------------------------------------
        # Extract cell ID
        # ------------------------------------------
        filename = os.path.basename(file_path)

        # Example:
        # SRR3136628_bismark_bt2.deduplicated.bismark.cov.gz
        # -> SRR3136628
        sample_id = filename.split("_")[0]

        # ------------------------------------------
        # Keep required columns only
        # ------------------------------------------
        clean_df = df[
            ["Position", "Meth_Pct"]
        ].copy()

        clean_df.rename(
            columns={"Meth_Pct": sample_id},
            inplace=True
        )

        clean_df.set_index(
            "Position",
            inplace=True
        )

        # Remove duplicated CpG coordinates
        if not clean_df.index.is_unique:

            n_dup = clean_df.index.duplicated().sum()

            print(
                f"[Warning] {sample_id}: "
                f"{n_dup} duplicated CpG positions removed."
            )

            clean_df = clean_df[
                ~clean_df.index.duplicated(
                    keep="first"
                )
            ]

        return clean_df

    except Exception as e:

        print(
            f"[Error] Failed to process "
            f"{os.path.basename(file_path)}: {e}"
        )

        return None


def merge_folder(
    input_dir,
    output_dir,
    dataset_name=None
):
    """
    Merge all .cov.gz files using an outer join.

    The outer join preserves CpGs observed in any cell, while
    unobserved CpGs remain missing (NA), which is appropriate
    for sparse single-cell methylation matrices used by estiMAge.
    """

    # ------------------------------------------
    # Find input files
    # ------------------------------------------
    files = sorted(
        [
            f
            for f in os.listdir(input_dir)
            if f.endswith(".cov.gz")
        ]
    )

    if not files:
        print(
            f"[Error] No .cov.gz files found in: "
            f"{input_dir}"
        )
        return False

    # ------------------------------------------
    # Dataset name
    # ------------------------------------------
    if dataset_name:
        current_dataset_name = dataset_name
    else:
        current_dataset_name = os.path.basename(
            os.path.normpath(input_dir)
        )

    print("=" * 60)
    print(
        f"Dataset: {current_dataset_name}"
    )
    print(
        f"Number of cells: {len(files)}"
    )
    print("=" * 60)

    # ------------------------------------------
    # Detect input format
    # ------------------------------------------
    first_file_path = os.path.join(
        input_dir,
        files[0]
    )

    has_chr, need_divide = detect_file_format(
        first_file_path
    )

    print(
        f"Chromosome prefix detected: "
        f"{'chr' if has_chr else 'no chr'}"
    )

    print(
        f"Methylation scale: "
        f"{'0-100' if need_divide else '0-1'}"
    )

    # ------------------------------------------
    # Process all cells
    # ------------------------------------------
    all_dataframes = []

    for file_name in tqdm(
        files,
        desc="Reading coverage files"
    ):

        file_path = os.path.join(
            input_dir,
            file_name
        )

        cell_df = process_single_file(
            file_path,
            has_chr,
            need_divide
        )

        if cell_df is not None:
            all_dataframes.append(cell_df)

    if not all_dataframes:
        print(
            "[Error] No valid methylation "
            "matrices were generated."
        )
        return False

    print(
        f"Successfully processed "
        f"{len(all_dataframes)} cells."
    )

    # ------------------------------------------
    # Merge cells
    # ------------------------------------------
    print(
        "Merging cells using outer join..."
    )

    try:

        merged_df = pd.concat(
            all_dataframes,
            axis=1,
            join="outer"
        )

        merged_df.index.name = "Position"

        merged_df.reset_index(
            inplace=True
        )

        print(
            f"Merged matrix shape: "
            f"{merged_df.shape}"
        )

        # ------------------------------------------
        # Save
        # ------------------------------------------
        os.makedirs(
            output_dir,
            exist_ok=True
        )

        output_filename = (
            f"estiMAge_"
            f"{current_dataset_name}.csv"
        )

        output_path = os.path.join(
            output_dir,
            output_filename
        )

        merged_df.to_csv(
            output_path,
            index=False
        )

        print(
            f"Output saved to: "
            f"{output_path}"
        )

        return True

    except Exception as e:

        print(
            f"[Error] Failed to merge "
            f"methylation matrices: {e}"
        )

        return False


def main():

    parser = argparse.ArgumentParser(
        description=(
            "Merge single-cell Bismark .cov.gz "
            "files into an estiMAge methylation matrix."
        )
    )

    parser.add_argument(
        "--input",
        "-i",
        required=True,
        help=(
            "Directory containing "
            ".cov.gz files."
        )
    )

    parser.add_argument(
        "--output",
        "-o",
        required=True,
        help=(
            "Directory in which to save "
            "the estiMAge input matrix."
        )
    )

    parser.add_argument(
        "--name",
        "-n",
        default=None,
        help=(
            "Dataset name used in the output "
            "filename. By default, the input "
            "directory name is used."
        )
    )

    args = parser.parse_args()

    # ------------------------------------------
    # Check input directory
    # ------------------------------------------
    if not os.path.isdir(args.input):

        print(
            f"[Error] Input directory does "
            f"not exist: {args.input}"
        )

        sys.exit(1)

    # ------------------------------------------
    # Run
    # ------------------------------------------
    success = merge_folder(
        input_dir=args.input,
        output_dir=args.output,
        dataset_name=args.name
    )

    if not success:
        sys.exit(1)

    print("\nPreprocessing completed successfully.")


if __name__ == "__main__":
    main()