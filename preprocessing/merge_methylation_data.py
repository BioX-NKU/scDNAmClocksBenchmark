#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Methylation Data Preprocessing Script
Description: Batch merges single-sample methylation files (.cov.gz) into a unified matrix.
Naming Convention:
  - inner join -> BayesAge_{dataset}.csv
  - outer join -> estiMAge_{dataset}.csv
"""

import os
import sys
import gzip
import argparse
import pandas as pd
from tqdm import tqdm

def detect_file_format(file_path):
    """
    Detects if the file needs 'chr' prefix added or methylation value scaling.
    """
    has_chr_prefix = False
    need_divide_100 = False
    
    try:
        with gzip.open(file_path, 'rt') as f:
            # Read first 5 rows to inspect format
            df_preview = pd.read_csv(f, sep='\t', header=None, dtype={0: str}, nrows=5)
            
            if len(df_preview) > 0:
                # Check Chromosome column (Column 0)
                first_chr = df_preview.iloc[0, 0]
                has_chr_prefix = str(first_chr).startswith('chr')
                
                # Check Methylation column (Column 3)
                if df_preview.shape[1] >= 4:
                    max_meth = df_preview.iloc[:, 3].astype(float).max()
                    need_divide_100 = max_meth > 1.0
    except Exception as e:
        print(f"[Warning] Failed to detect format for {os.path.basename(file_path)}: {e}")
        has_chr_prefix = False 
        need_divide_100 = True
        
    return has_chr_prefix, need_divide_100

def process_single_file(file_path, has_chr_prefix, need_divide_100):
    """
    Reads and processes a single .cov.gz file.
    Returns a DataFrame with 'Position' as index and one column of methylation values.
    """
    try:
        with gzip.open(file_path, 'rt') as f:
            df = pd.read_csv(f, sep='\t', header=None, dtype={0: str})
        
        # Standardize columns
        df.columns = ['Chromosome', 'Start', 'End', 'Meth_Pct', 'C_meth', 'C_unmeth']
        
        # Construct Position Index
        if not has_chr_prefix:
            df['Position'] = 'chr' + df['Chromosome'] + '_' + df['Start'].astype(str)
        else:
            df['Position'] = df['Chromosome'] + '_' + df['Start'].astype(str)
            
        # Normalize Methylation Values
        if need_divide_100:
            df['Meth_Pct'] = df['Meth_Pct'] / 100.0
            
        # Extract Sample ID from filename
        sample_id = os.path.basename(file_path).split('_')[0]
        
        # Create minimal DataFrame
        clean_df = df[['Position', 'Meth_Pct']].copy()
        clean_df.rename(columns={'Meth_Pct': sample_id}, inplace=True)
        clean_df.set_index('Position', inplace=True)
        
        # Drop duplicates
        if not clean_df.index.is_unique:
            clean_df = clean_df[~clean_df.index.duplicated(keep='first')]
            
        return clean_df

    except Exception as e:
        print(f"[Error] Failed to process file {file_path}: {e}")
        return None

def merge_folder(input_dir, output_dir, method='inner', dataset_name=None):
    """
    Main logic to merge all .cov.gz files in a directory.
    """
    # 1. Find files
    files = sorted([f for f in os.listdir(input_dir) if f.endswith('.cov.gz')])
    
    if not files:
        print(f"[Skip] No .cov.gz files found in {input_dir}")
        return

    # Determine Dataset Name (from folder name if not provided)
    if dataset_name:
        current_dataset_name = dataset_name
    else:
        current_dataset_name = os.path.basename(os.path.normpath(input_dir))

    print(f"\nProcessing Dataset: {current_dataset_name} | Files: {len(files)} | Method: {method.upper()}")

    # 2. Detect Format
    first_file_path = os.path.join(input_dir, files[0])
    has_chr, need_div = detect_file_format(first_file_path)

    # 3. Process all files
    all_dataframes = []
    for file_name in tqdm(files, desc="  > Reading files"):
        file_path = os.path.join(input_dir, file_name)
        df = process_single_file(file_path, has_chr, need_div)
        if df is not None:
            all_dataframes.append(df)

    if not all_dataframes:
        print("  [Error] No valid dataframes created.")
        return

    # 4. Merge
    print(f"  > Merging {len(all_dataframes)} samples using '{method}' join...")
    try:
        merged_df = pd.concat(all_dataframes, axis=1, join=method)
        
        merged_df.reset_index(inplace=True)
        merged_df.rename(columns={'index': 'Position'}, inplace=True)
        
        print(f"  > Merge Complete. Shape: {merged_df.shape}")

        # === 5. New Naming Logic ===
        if method == 'inner':
            output_filename = f"BayesAge_{current_dataset_name}.csv"
        elif method == 'outer':
            output_filename = f"estiMAge_{current_dataset_name}.csv"
        else:
            # Fallback for other methods
            output_filename = f"merged_{current_dataset_name}_{method}.csv"

        output_path = os.path.join(output_dir, output_filename)
        
        merged_df.to_csv(output_path, index=False)
        print(f"  > Saved to: {output_path}")
        
    except Exception as e:
        print(f"  [Error] Merge failed: {e}")

def main():
    parser = argparse.ArgumentParser(description="Batch merge methylation .cov.gz files.")
    
    parser.add_argument('--input', '-i', required=True, help="Path to input directory.")
    parser.add_argument('--output', '-o', required=True, help="Output directory.")
    parser.add_argument('--method', '-m', choices=['inner', 'outer', 'both'], default='inner', help="Merge method.")
    
    # Optional: Allow user to specify the dataset name explicitly
    parser.add_argument('--name', '-n', help="Custom dataset name (default: input folder name).")

    args = parser.parse_args()

    os.makedirs(args.output, exist_ok=True)
    
    if not os.path.exists(args.input):
        print(f"Error: Input directory '{args.input}' does not exist.")
        sys.exit(1)

    methods_to_run = ['inner', 'outer'] if args.method == 'both' else [args.method]
    
    for m in methods_to_run:
        merge_folder(args.input, args.output, m, args.name)

    print("\nAll tasks completed.")

if __name__ == "__main__":
    main()