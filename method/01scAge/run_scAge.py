import argparse
import os
import sys
import shutil
import subprocess
import pandas as pd
import glob

# ==========================================
# 1. Environment Setup: Dynamic loading of scAge from lib
# ==========================================
# Get the directory of the current script
CURRENT_DIR = os.path.dirname(os.path.abspath(__file__))
# Define the library directory
LIB_DIR = os.path.join(CURRENT_DIR, 'lib')
sys.path.append(LIB_DIR)

try:
    import scAge
except ImportError:
    print(f"Error: Cannot find 'scAge' library in {LIB_DIR}")
    print("Please make sure you copied the scAge source code into the 'lib' folder.")
    sys.exit(1)

def parse_args():
    parser = argparse.ArgumentParser(description="Run scAge Benchmark")
    
    # Required arguments
    parser.add_argument('--input', required=True, help='Path to directory containing raw .cov files')
    parser.add_argument('--ref', required=True, help='Path to the .tsv.gz reference model')
    parser.add_argument('--output', required=True, help='Path to save the final prediction CSV')
    
    # Optional arguments
    parser.add_argument('--meta', default=None, help='(Optional) Path to metadata CSV to join with results')
    parser.add_argument('--cores', type=int, default=1, help='Number of CPU cores (default: 1)')
    
    # scAge specific parameters
    parser.add_argument('--selection_mode', default='percentile')
    parser.add_argument('--cpg_param', type=float, default=1, help='Top percentile (e.g., 1 for top 1%)')
    
    return parser.parse_args()

def main():
    args = parse_args()

    # Define temporary directories (located near the output file to keep source clean)
    out_dir_base = os.path.dirname(os.path.abspath(args.output))
    temp_process_dir = os.path.join(out_dir_base, "temp_scAge_processed/")
    temp_result_dir = os.path.join(out_dir_base, "temp_scAge_raw_results/")
    
    # Clean up or create temporary directories
    for d in [temp_process_dir, temp_result_dir]:
        if os.path.exists(d):
            shutil.rmtree(d)
        os.makedirs(d)

    print("Starting scAge Benchmark...")
    print(f"Input Directory: {args.input}")
    print(f"Reference File: {args.ref}")

    # ==========================================
    # Step 1: Data Processing (Coverage -> Binary)
    # ==========================================
    print("\n[Step 1/3] Processing coverage files...")
    
    try:
        scAge.process_coverage(
            cov_directory=args.input,
            n_cores=args.cores,
            max_met=100,
            split="_",
            chunksize=1,
            binarization="round",
            output_path=temp_process_dir
        )
        
        # Compress intermediate files (required by scAge)
        print("Compressing intermediate files...")
        subprocess.run(f"gzip -f {os.path.join(temp_process_dir, '*')}", shell=True, check=True)
        
    except Exception as e:
        print(f"Error during processing: {e}")
        sys.exit(1)

    # ==========================================
    # Step 2: Running Inference
    # ==========================================
    print("\n[Step 2/3] Running scAge prediction...")
    
    # Use a fixed run name to locate files later
    run_name = "benchmark_run"
    
    try:
        scAge.run_scAge(
            single_cell_dir_or_dict=temp_process_dir,
            single_cell_set_name=run_name,
            reference_data=args.ref,
            selection_mode=args.selection_mode,
            CpG_parameter=args.cpg_param,
            zero_met_replacement=0.001,
            one_met_replacement=0.999,
            min_age=-20,
            max_age=60,
            age_step=0.1,
            n_cores=args.cores,
            uncertainty=1,
            output_path=temp_result_dir,
            chunksize=1
        )
    except Exception as e:
        print(f"Error during inference: {e}")
        sys.exit(1)

    # ==========================================
    # Step 3: Formatting Output
    # ==========================================
    print("\n[Step 3/3] Formatting and saving results...")

    # scAge output filenames contain parameters, so use glob to find the result
    # Expected pattern: benchmark_run-train(...)-mode(...).tsv
    search_pattern = os.path.join(temp_result_dir, "*.tsv")
    found_files = glob.glob(search_pattern)
    
    if not found_files:
        print("Error: scAge finished but no output .tsv file was found.")
        sys.exit(1)
        
    raw_result_path = found_files[0] 
    print(f"Found raw result: {os.path.basename(raw_result_path)}")

    # Read the result
    df = pd.read_csv(raw_result_path, sep="\t", index_col=0)
    
    # Standardize the index name
    df.index.name = "Cell_ID"
    
    # Merge with metadata if provided
    if args.meta:
        if os.path.exists(args.meta):
            print(f"Merging with metadata: {args.meta}")
            try:
                # Assuming meta is CSV and the first column is CellID
                meta_df = pd.read_csv(args.meta, index_col=0) 
                # Use join (left join by default)
                df = df.join(meta_df)
                print(f"Merged dimensions: {df.shape}")
            except Exception as e:
                print(f"Warning: Failed to merge metadata ({e}). Saving predictions only.")
        else:
            print(f"Warning: Metadata file not found: {args.meta}")

    # Ensure output directory exists
    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    
    # Save final result
    df.to_csv(args.output, sep='\t')
    
    print(f"Success! Results saved to: {args.output}")

    # ==========================================
    # Cleanup
    # ==========================================
    # Remove temporary directories to save space
    shutil.rmtree(temp_process_dir)
    shutil.rmtree(temp_result_dir)
    print("Temporary files cleaned up.")

if __name__ == "__main__":
    main()