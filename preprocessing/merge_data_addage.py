#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Script: Add Age to Methylation Matrix
Description: 
    Transposes a methylation matrix (CpG x Sample) to (Sample x CpG), 
    aligns it with metadata, and adds an 'Age' column.
    Designed for BayesAge input preparation.
"""

import pandas as pd
import os
import sys
import argparse

def process_single_matrix(
    input_file, 
    meta_file, 
    output_file, 
    position_col='Position', 
    meta_age_col='age_month', 
    meta_sample_col='sample_id'
):
    """
    Reads a methylation matrix, transposes it, maps ages from metadata, and saves the result.
    """
    
    # 1. Read Methylation Data
    print(f"Loading methylation data: {input_file}")
    if not os.path.exists(input_file):
        print(f"[Error] File not found: {input_file}")
        return False
        
    try:
        # Use sep=None to auto-detect comma or tab
        df = pd.read_csv(input_file, sep=None, engine='python')
        print(f"  > Shape: {df.shape}")
    except Exception as e:
        print(f"[Error] Failed to read input: {e}")
        return False

    # 2. Transpose (Performance Optimized)
    print("Transposing data (CpG x Sample -> Sample x CpG)...")
    if position_col not in df.columns:
        print(f"[Error] Position column '{position_col}' missing.")
        return False

    # Set Position as index to allow fast transpose
    df.set_index(position_col, inplace=True)
    
    # Transpose
    new_df = df.transpose()
    
    # Reset index so 'SampleID' becomes a column
    new_df.reset_index(inplace=True)
    new_df.rename(columns={'index': 'SampleID'}, inplace=True)
    
    print(f"  > Transposed. Samples: {len(new_df)}, CpGs: {len(new_df.columns) - 1}")

    # 3. Read Metadata
    print(f"Loading metadata: {meta_file}")
    try:
        df_meta = pd.read_csv(meta_file)
    except Exception as e:
        print(f"[Error] Failed to read metadata: {e}")
        return False

    # Check columns
    if meta_sample_col not in df_meta.columns or meta_age_col not in df_meta.columns:
        print(f"[Error] Metadata missing required columns: {meta_sample_col} or {meta_age_col}")
        return False

    # 4. Map Ages
    # Create dictionary {sample_id: age}
    age_mapping = dict(zip(df_meta[meta_sample_col], df_meta[meta_age_col]))
    
    sample_ids = new_df['SampleID'].tolist()
    ages = []
    missing_count = 0
    
    for sample in sample_ids:
        # Try exact match first, then string match (handle int vs str issues)
        if sample in age_mapping:
            ages.append(age_mapping[sample])
        elif str(sample) in age_mapping:
            ages.append(age_mapping[str(sample)])
        else:
            ages.append(None)
            missing_count += 1
    
    if missing_count > 0:
        print(f"  [Warning] {missing_count} samples matched no age in metadata.")

    # Add Age Column
    new_df['Age'] = ages
    
    # Optional: Filter rows with no age (BayesAge usually fails without age)
    # new_df = new_df.dropna(subset=['Age'])

    # 5. Save Result
    os.makedirs(os.path.dirname(os.path.abspath(output_file)), exist_ok=True)
    
    # BayesAge requires Tab-separated
    new_df.to_csv(output_file, sep="\t", index=False)
    print(f"Success! Saved to: {output_file}")
    
    return True

def main():
    parser = argparse.ArgumentParser(description="Add Age column to methylation matrix.")
    
    parser.add_argument('--input', '-i', required=True, help="Input methylation matrix (csv).")
    parser.add_argument('--metadata', '-m', required=True, help="Metadata CSV with ages.")
    parser.add_argument('--output', '-o', required=True, help="Output path (csv).")
    
    # Optional args for column names
    parser.add_argument('--pos-col', default='Position', help="Column name for CpG Position.")
    parser.add_argument('--sample-col', default='sample_id', help="Metadata column for Sample ID.")
    parser.add_argument('--age-col', default='age_month', help="Metadata column for Age.")

    args = parser.parse_args()

    process_single_matrix(
        input_file=args.input,
        meta_file=args.metadata,
        output_file=args.output,
        position_col=args.pos_col,
        meta_age_col=args.age_col,
        meta_sample_col=args.sample_col
    )

if __name__ == "__main__":
    main()