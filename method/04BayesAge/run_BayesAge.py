import pandas as pd
import numpy as np
import os
import sys
import argparse
import shutil
from sklearn.feature_selection import VarianceThreshold

# ==========================================
# 0. Environment Setup (Load BayesAge Library)
# ==========================================
CURRENT_DIR = os.path.dirname(os.path.abspath(__file__))
LIB_DIR = os.path.join(CURRENT_DIR, 'lib')
sys.path.append(LIB_DIR)

try:
    from BayesAge import construct_reference
    from BayesAge import bdAge
except ImportError:
    print(f"Error: Cannot find 'BayesAge' library in {LIB_DIR}")
    sys.exit(1)

def parse_args():
    parser = argparse.ArgumentParser(description="Run BayesAge LOOCV with Filtering and Raw Data Mapping")
    parser.add_argument('--input', required=True, help='Path to the aggregated methylation CSV/TSV matrix (Beta Values)')
    parser.add_argument('--raw_dir', required=True, help='Directory containing raw .cov/.txt files with counts')
    parser.add_argument('--output_dir', required=True, help='Base directory to save results')
    parser.add_argument('--cores', type=int, default=8, help='Number of CPU cores')
    return parser.parse_args()

def main():
    args = parse_args()
    
    # --- Directory Setup ---
    base_out_dir = os.path.abspath(args.output_dir)
    dir_filtered_data = os.path.join(base_out_dir, "LOOCV_methylation_data_var0.1")
    dir_refs = os.path.join(base_out_dir, "LOOCV_reference_model_var0.1")
    dir_test_data = os.path.join(base_out_dir, "LOOCV_testdata_var0.1")
    dir_predictions = os.path.join(base_out_dir, "LOOCV_pre_var0.1")
    dir_temp_run = os.path.join(base_out_dir, "LOOCV_temp_runtime")

    for d in [dir_filtered_data, dir_refs, dir_test_data, dir_predictions, dir_temp_run]:
        os.makedirs(d, exist_ok=True)

    print("="*60)
    print("Starting BayesAge LOOCV Pipeline")
    print("="*60)

    # ==========================================
    # Step 1: Loading and Filtering Data
    # ==========================================
    print("\n[Step 1] Loading and Filtering Data...")
    
    # Improved reading logic: Auto-detect separator
    print(f"  Attempting to auto-detect separator for: {args.input}")
    try:
        df = pd.read_csv(args.input, sep=None, engine='python')
    except Exception as e:
        print(f"  Auto-detect failed, retrying with tab delimiter... ({e})")
        df = pd.read_csv(args.input, sep='\t')

    print(f"  Original shape: {df.shape}")

    # Safety check: if read as 1 column, force tab
    if df.shape[1] < 2:
        print("  Warning: Only 1 column detected. Force retrying with TAB delimiter...")
        df = pd.read_csv(args.input, sep='\t')
        print(f"  Shape after retry: {df.shape}")

    first_column = df.iloc[:, 0]       
    middle_columns = df.iloc[:, 1:-1]  
    last_column = df.iloc[:, -1]      

    # 1.1 Filter CpGs that are 0 in >70% of samples
    print("  Filtering columns with >70% zeros...")
    middle_columns = middle_columns.apply(pd.to_numeric, errors='coerce')
    zero_ratio = (middle_columns == 0).sum() / middle_columns.shape[0]
    filtered_columns_idx = zero_ratio[zero_ratio < 0.7].index
    middle_columns = middle_columns[filtered_columns_idx]
    print(f"  Shape after zero filter: {middle_columns.shape}")

    # 1.2 Filter low variance CpGs (threshold=0.1)
    print("  Filtering columns with Variance < 0.1...")
    selector = VarianceThreshold(threshold=0.1)
    try:
        selector.fit(middle_columns)
        selected_columns = middle_columns.columns[selector.get_support()]
        middle_columns = middle_columns[selected_columns]
    except ValueError as e:
        print(f"  VarianceThreshold failed: {e}")
        print("  Skipping variance filter.")

    final_df3 = pd.concat([first_column, middle_columns, last_column], axis=1)
    print(f"  Final shape after filtering: {final_df3.shape}")

    valid_cpg_positions = set(middle_columns.columns)

    # 1.3 Save LOOCV training splits
    print("  Saving LOOCV training splits...")
    for idx, row in final_df3.iterrows():
        sample_id = str(row.iloc[0])
        reduced_df = final_df3.drop(index=idx)
        filename = f"{sample_id}_methylation_data.csv"
        reduced_df.to_csv(os.path.join(dir_filtered_data, filename), sep='\t', index=False)
    
    print("  All LOOCV split files saved.")

    # ==========================================
    # Step 2: Construct Reference Models
    # ==========================================
    print("\n[Step 2] Constructing Reference Models...")
    
    train_files = sorted([f for f in os.listdir(dir_filtered_data) if f.endswith("_methylation_data.csv")])
    
    for file in train_files:
        sample_id = file.split("_")[0]
        training_matrix_path = os.path.join(dir_filtered_data, file)
        ref_name = f"reference_model_{sample_id}"
        
        # Check if reference exists
        ref_exists = False
        for ext in ['', '.tsv', '.txt']:
            if os.path.exists(os.path.join(dir_refs, ref_name + ext)):
                ref_exists = True
                break
        
        if ref_exists:
             print(f"  Reference for {sample_id} already exists, skipping construction.")
             continue

        print(f"  Processing {sample_id} ...")
        
        try:
            construct_reference(
                training_matrix=training_matrix_path,
                reference_name=ref_name,
                output_path=dir_refs + os.sep,
                zero_met_replacement=0.001,
                one_met_replacement=0.999,
                min_age=0,
                max_age=100,
                age_step=1,
                tau=0.9 
            )
        except Exception as e:
            print(f"  Error constructing reference for {sample_id}: {e}")

    print("  Reference construction done.")

    # ==========================================
    # Step 3: Build Test Data from Raw Counts
    # ==========================================
    print("\n[Step 3] Building Test Data from Raw Counts...")
    
    sample_ids = [str(sid) for sid in final_df3.iloc[:, 0].tolist()]

    for sample_id in sample_ids:
        # Check if test file exists
        output_test_filename = f"{sample_id}_methylation_data.tsv"
        output_test_path = os.path.join(dir_test_data, output_test_filename)
        

        # if os.path.exists(output_test_path):
        #     print(f"  Test data for {sample_id} already exists.")
        #     continue

        matched_files = [f for f in os.listdir(args.raw_dir) if sample_id in f and (f.endswith('.cov') or f.endswith('.txt') or f.endswith('.tsv') or '.cov' in f)]
        
        if len(matched_files) == 0:
            print(f"  Warning: No raw file found for {sample_id} in {args.raw_dir}, skipping.")
            continue
        
        raw_file_path = os.path.join(args.raw_dir, matched_files[0])
        
        try:
            # Read Raw Data
            try:
                df_raw = pd.read_csv(raw_file_path, sep=None, engine='python', header=None, dtype={0: str})
            except:
                df_raw = pd.read_csv(raw_file_path, sep='\t', header=None, dtype={0: str})
            
            if df_raw.shape[1] >= 6:
                df_raw.columns = ['Chromosome', 'Start', 'End', 'Methylation_Percentage', 'C_methylated', 'C_unmeth'] + list(df_raw.columns[6:])
            else:
                 print(f"  Error: Raw file {raw_file_path} has fewer columns than expected.")
                 continue

            df_raw['Position'] = df_raw['Chromosome'].astype(str) + '_' + df_raw['Start'].astype(str)
            df_raw['Mc'] = df_raw['C_methylated']
            df_raw['Nc'] = df_raw['C_methylated'] + df_raw['C_unmeth']
            
            df_raw = df_raw.assign(ChrPos=df_raw['Position'])[['ChrPos', 'Mc', 'Nc']]
            

            before_dedup = df_raw.shape[0]
            df_raw = df_raw.drop_duplicates(subset=['ChrPos'], keep='first')
            after_dedup = df_raw.shape[0]
            if before_dedup != after_dedup:
                print(f"  [Fix] Dropped {before_dedup - after_dedup} duplicate CpGs for {sample_id}")

            filtered_test_df = df_raw[df_raw['ChrPos'].isin(valid_cpg_positions)].copy()
            
            filtered_test_df.to_csv(output_test_path, sep="\t", index=False)
            print(f"  Saved test data: {sample_id} ({filtered_test_df.shape[0]} CpGs)")
            
        except Exception as e:
            print(f"  Error processing raw data for {sample_id}: {e}")

    # ==========================================
    # Step 4: Run Prediction (bdAge)
    # ==========================================
    print("\n[Step 4] Running Prediction (bdAge)...")
    
    test_files = sorted([f for f in os.listdir(dir_test_data) if f.endswith("_methylation_data.tsv")])

    for filename in test_files:
        sample_id = filename.split("_")[0]
        ref_model_name = f"reference_model_{sample_id}"
        
        # Check all extensions
        ref_path = None
        for ext in ['.tsv', '.txt', '']:
            p = os.path.join(dir_refs, f"{ref_model_name}{ext}")
            if os.path.exists(p):
                ref_path = p
                break
        
        if ref_path is None:
            print(f"  No reference model found for {sample_id}. Skipping.")
            continue
        else:
            print(f"  Found reference: {ref_path}")

        temp_sample_dir = os.path.join(dir_temp_run, sample_id)
        os.makedirs(temp_sample_dir, exist_ok=True)
        
        src_file = os.path.join(dir_test_data, filename)
        dst_file = os.path.join(temp_sample_dir, filename)
        shutil.copy2(src_file, dst_file)
        
        print(f"  Predicting {sample_id} ...")
        
        try:
            bdAge(
                sample_dir_or_dict = os.path.join(temp_sample_dir, ''),
                sample_set_name = f"{sample_id}_test",
                reference_data = ref_path,
                output_path = dir_predictions + os.sep,
                selection_mode = "percentile",
                CpG_parameter = 1,
                min_age = 0,
                max_age = 100,
                age_step = 1,
                n_cores = args.cores,
                chunksize = args.cores
            )
        except Exception as e:
             print(f"  Error predicting {sample_id}: {e}")

    # ==========================================
    # Step 5: Merge Results
    # ==========================================
    print("\n[Step 5] Merging Results...")
    
    all_results = []
    for fname in os.listdir(dir_predictions):
        if fname.endswith(".tsv") and "_test" in fname:
            file_path = os.path.join(dir_predictions, fname)
            sample_id = fname.split("_test")[0] 

            try:
                sub_df = pd.read_csv(file_path, sep="\t")
                sub_df.insert(0, "SampleID", sample_id)
                all_results.append(sub_df)
            except Exception as e:
                print(f"  Failed to read {file_path}: {e}")

    if all_results:
        final_df = pd.concat(all_results, ignore_index=True)
        if "SampleID" in final_df.columns:
            final_df = final_df.sort_values("SampleID")
        
        final_output_path = os.path.join(args.output_dir, "BayesAge_LOOCV_Final_Predictions.csv")
        final_df.to_csv(final_output_path, index=False)
        print(f"\n All Done! Final merged result saved to:\n{final_output_path}")
        print(final_df.head())
    else:
        print("\n No results found to merge.")

if __name__ == "__main__":
    main()