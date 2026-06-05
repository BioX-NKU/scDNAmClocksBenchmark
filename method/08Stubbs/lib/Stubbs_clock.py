import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import os
import gzip
from tqdm import tqdm
from sklearn.preprocessing import StandardScaler 

# =============================================================================
# 1. load_input_data 
# =============================================================================
def load_input_data(input_path, verbose=True):
    """
    Read .cov.gz files or CSV files individually.
    """
    # Single cov.gz file
    if input_path.endswith('.cov.gz'):
        if verbose:
            print(f" Detected single .cov.gz input file: {input_path}")
        try:
            with gzip.open(input_path, 'rt') as f:
                df = pd.read_csv(f, sep='\t', header=None, dtype={0: str})
        except Exception as e:
            print(f" Failed to read cov.gz: {e}")
            raise
        
        if df.shape[1] < 4:
            raise ValueError("cov.gz file has abnormal number of columns, expected at least 4 columns")
        
        df = df.iloc[:, :6]
        df.columns = [
            'Chromosome', 'Start', 'End',
            'Methylation_Percentage', 'C_methylated', 'C_unmeth'
        ]
        
        chrom = df['Chromosome'].astype(str)
        chrom = chrom.where(chrom.str.startswith('chr'), 'chr' + chrom)
        # Critical: Create 'Position' to match Stubbs clock format
        df['Position'] = chrom + '_' + df['Start'].astype(str)
        
        df['Methylation_Percentage'] = pd.to_numeric(
            df['Methylation_Percentage'], errors='coerce'
        )
        
        max_val = df['Methylation_Percentage'].max()
        # Stubbs requires 0-1 range, same as Thompson
        if pd.notna(max_val) and max_val > 1.5: # Relax to 1.5
            if verbose:
                print(f" Max methylation value {max_val:.2f} > 1.5, treating as 0-100%, dividing by 100")
            df['Methylation_Percentage'] = df['Methylation_Percentage'] / 100.0
        else:
            if verbose and pd.notna(max_val):
                print(f" Max methylation value {max_val:.2f}, treating as 0-1 range, no scaling")
        
        base = os.path.basename(input_path)
        if base.endswith('.cov.gz'):
            base = base[:-7]
        sample_id = base 
        
        data = pd.DataFrame({
            'Position': df['Position'],
            sample_id: df['Methylation_Percentage']
        })
        
        if verbose:
            print(f" Single sample data loaded: Sample {sample_id}")
        return data

    # If CSV, read merged data
    elif input_path.endswith('.csv'):
        if verbose:
            print(" Detected CSV input file, parsing as multi-sample matrix")
        try:
            data = pd.read_csv(input_path)
        except Exception as e:
            print(f" Failed to read CSV: {e}")
            raise
        
        if 'Position' not in data.columns:
            raise ValueError("CSV input data must contain 'Position' column!")
        
        if verbose:
            print(f" Successfully loaded CSV data, dimensions: {data.shape}")
        return data
    else:
        raise ValueError(f"Unsupported file type: {input_path} (Only .cov.gz or .csv supported)")


# =============================================================================
# 2. _save_stubbs_plot Helper Function (No changes needed)
# =============================================================================
def _save_stubbs_plot(results, output_dir, clock_name, input_base, verbose=True):
    """
    Save visualization plots for Stubbs prediction results.
    """
    if verbose:
        print(f"\n Generating visualization plots (based on {len(results)} samples)...")
        
    try:
        age_scores = results['Age_Score'].values
        predicted_ages_weeks = results['Predicted_Age_Weeks'].values
        predicted_ages_months = results['Predicted_Age_Months'].values
        sample_ids = results['Sample_ID'].tolist()

        fig, axes = plt.subplots(1, 2, figsize=(14, 5))
        
        # ... (Internal plotting logic unchanged) ...
        axes[0].hist(predicted_ages_months, 
                     bins=min(20, max(1, len(predicted_ages_months))), # Ensure bins >= 1
                     edgecolor='black', alpha=0.7, color='steelblue')
        axes[0].set_xlabel('Predicted Age (months)', fontsize=12)
        axes[0].set_ylabel('Frequency', fontsize=12)
        axes[0].set_title('Distribution of Predicted Ages', fontsize=14, fontweight='bold')
        axes[0].axvline(predicted_ages_months.mean(), color='red', linestyle='--', 
                          linewidth=2, label=f'Mean: {predicted_ages_months.mean():.1f} months')
        axes[0].legend()
        axes[0].grid(True, alpha=0.3)
        
        scatter = axes[1].scatter(age_scores, predicted_ages_weeks, 
                                 c=predicted_ages_months, cmap='viridis', 
                                 s=100, alpha=0.7, edgecolors='black')
        axes[1].set_xlabel('Methylation Age Score', fontsize=12)
        axes[1].set_ylabel('Predicted Age (weeks)', fontsize=12)
        axes[1].set_title('Score vs Predicted Age', fontsize=14, fontweight='bold')
        axes[1].grid(True, alpha=0.3)
        
        cbar = plt.colorbar(scatter, ax=axes[1])
        cbar.set_label('Age (months)', fontsize=10)
        
        if len(sample_ids) <= 20:
            for i, txt in enumerate(sample_ids):
                axes[1].annotate(txt, (age_scores[i], predicted_ages_weeks[i]), 
                                 fontsize=8, alpha=0.7)
        
        plt.tight_layout()
        
        # plot_path = os.path.join(output_dir, f'Stubbs_age_predictions_{clock_name}_{input_base}.png')
        # plt.savefig(plot_path, dpi=300, bbox_inches='tight')
        
        # if verbose:
        #     print(f" Visualization saved to: {plot_path}")
        
        plt.close()
    
    except Exception as e:
        if verbose:
            print(f" Plotting failed: {e}")
        plt.close()


# =============================================================================
# 3. Directory Processing Function (Updated - Passing new arguments)
# =============================================================================
def process_directory_for_stubbs(input_dir, output_dir, clock_file, 
                                 mean_file, std_file, # <-- (New) Passing mean/std
                                 **kwargs):
    """
    (Updated)
    Predict sample by sample and merge results.
    """
    files = sorted([f for f in os.listdir(input_dir) if f.endswith('.cov.gz')])
    if not files:
        print(f" No .cov.gz files found in directory {input_dir}")
        return None
        
    all_results = []
    
    print(f"Found {len(files)} .cov.gz files in total, starting prediction (Stubbs)...")
    
    verbose = kwargs.get('verbose', True)
    original_save_plot = kwargs.get('save_plot', True)
    
    for file in tqdm(files, desc="Processing files in directory (Stubbs)"):
        file_path = os.path.join(input_dir, file)
        
        # (New) Passing mean_file and std_file
        result_df = stubbs_age_prediction(
            file_path, 
            output_dir, 
            clock_file, 
            mean_file=mean_file,  # <-- Pass
            std_file=std_file,   # <-- Pass
            save_plot=False,      # Force plot saving off
            verbose=verbose
        )
        
        if result_df is not None and not result_df.empty:
            all_results.append(result_df)
        else:
            if verbose:
                print(f" Sample {file} returned no valid prediction, skipped.")

    # Merge all results and output
    if not all_results:
        print(" No files successfully processed, cannot merge results.")
        return None
        
    combined_results = pd.concat(all_results, axis=0, ignore_index=True)
    
    clock_basename = os.path.basename(clock_file)
    clock_name = os.path.splitext(clock_basename)[0]
    
    combined_output_file = os.path.join(output_dir, f'COMBINED_Stubbs_predicted_ages_{clock_name}.csv')
    combined_results.to_csv(combined_output_file, index=False)
    
    if verbose:
        print("\n" + "="*70)
        print(f" Directory processing complete! Prediction results for all samples merged and saved to:")
        print(combined_output_file)
        print("="*70)
        print("Merged results preview (first 10 rows):")
        print(combined_results.head(10).to_string(index=False))
    
    # Generate a consolidated plot after directory processing is complete
    if original_save_plot and not combined_results.empty:
        _save_stubbs_plot(combined_results, output_dir, clock_name, "COMBINED", verbose)
    
    return combined_results


# =============================================================================
# 4. stubbs_age_prediction (Main Function) - Core Modifications
# =============================================================================
def stubbs_age_prediction(input_file, 
                          output_dir, 
                          clock_file,
                          mean_file,
                          std_file,
                          save_plot=True,
                          verbose=True):
    """
    Predict mouse age using Stubbs DNA Methylation Clock.
    (Updated to use *global* mean/std for *sample-by-sample* prediction)
    """
    
    # --- 1. Directory Detection (Now working correctly) ---
    if os.path.isdir(input_file):
        if verbose:
            print(f" Detected input as directory: {input_file}")
            print(" Starting (Stubbs) sample-by-sample processing mode...")
        # (New) Passing mean/std file paths
        return process_directory_for_stubbs(
            input_file, 
            output_dir, 
            clock_file=clock_file, 
            mean_file=mean_file, # <-- Pass
            std_file=std_file,   # <-- Pass
            save_plot=save_plot,
            verbose=verbose
        )

    if verbose:
        print("="*70)
        print("Stubbs DNA Methylation Clock - Age Prediction")
        print("="*70)
        print(f"Input file: {input_file}")
        print(f"Output directory: {output_dir}")
        print(f"Model file: {clock_file}")
        print(f"Mean file: {mean_file}") # (New)
        print(f"Std file: {std_file}") # (New)
        print("="*70 + "\n")
    
    # --- 2. Load Data ---
    try:
        data = load_input_data(input_file, verbose=verbose)
        if verbose:
            print(f" Successfully loaded test data (Dimensions: {data.shape})")
    except Exception as e:
        print(f" Failed to load data: {e}")
        return None
    
    try:
        stubbs_mm9 = pd.read_csv(clock_file)
        # Create CpG_ID matching 'Position' column from load_input_data
        stubbs_mm9['CpG_ID'] = ('chr' + stubbs_mm9['Chromosome'].astype(int).astype(str) + 
                               '_' + stubbs_mm9['Coordinate'].astype(str))
        if verbose:
            print(f" Successfully loaded Stubbs clock (Requires {len(stubbs_mm9)} CpG sites)")
    except Exception as e:
        print(f" Failed to load model: {e}")
        return None
    
    # ========== 2. Transpose Data (Unchanged) ==========
    data_transposed = data.set_index('Position').T
    
    if verbose:
        print(f"\n Data Transposition (Sample count: {data_transposed.shape[0]})")
    
    # ========== 3. Match CpG Sites (Unchanged) ==========
    common_cpgs = list(set(stubbs_mm9['CpG_ID']) & set(data_transposed.columns))
    
    if verbose:
        print(f"\n Found {len(common_cpgs)}/{len(stubbs_mm9)} matching CpG sites in test data")
        
    if len(common_cpgs) == 0:
        print(f" Warning: 0 matching CpG sites found! Check 'Position' format (e.g., 'chr1_12345')")
        return None
        
    stubbs_matched = stubbs_mm9[stubbs_mm9['CpG_ID'].isin(common_cpgs)].copy()
    stubbs_matched = stubbs_matched.set_index('CpG_ID')
    
    # ========== 4. Missing Value Analysis per Sample (Unchanged) ==========
    sample_ids = data_transposed.index.tolist()
    missing_per_sample = {}
    stubbs_all_cpgs = set(stubbs_mm9['CpG_ID'])

    if verbose:
        print(f"\n Missing Value Analysis (per sample):")
    
    for sample_id in sample_ids:
        sample_data = data_transposed.loc[sample_id]
        missing_count = 0
        for cpg in stubbs_all_cpgs:
            if cpg not in sample_data.index or pd.isna(sample_data.get(cpg)):
                missing_count += 1
        missing_per_sample[sample_id] = missing_count
        if verbose:
            print(f"      {sample_id}: {missing_count}/{len(stubbs_all_cpgs)} ({missing_count/len(stubbs_all_cpgs)*100:.1f}%)")

    # ==============================================================
    # ========== 5 & 6. (Core Modification) Imputation & Manual Standardization ==========
    # ==============================================================
    
    # 5a. Extract *raw* methylation data for matching sites
    methylation_data = data_transposed[common_cpgs].copy()

    try:
        if verbose:
            print(f"\n Loading pre-calculated global mean/std...")
        
        # 5b. Load global mean/std
        global_means = pd.read_csv(mean_file, index_col=0).squeeze("columns")
        global_stds = pd.read_csv(std_file, index_col=0).squeeze("columns")

        # 5c. **New: Missing Value Imputation (Using *Global* Mean)**
        missing_count = methylation_data.isnull().sum().sum()
        if missing_count > 0:
            if verbose:
                print(f"  ... Found {missing_count} missing values, imputing with *global* mean...")
            methylation_data_filled = methylation_data.fillna(global_means)
        else:
            if verbose:
                print("  ... No intra-sample missing values found.")
            methylation_data_filled = methylation_data

        # 5d. **New: Manual Standardization**
        if verbose:
            print(f"  ... Standardizing using *global* mean/std...")
            
        means_aligned = global_means.reindex(methylation_data_filled.columns)
        stds_aligned = global_stds.reindex(methylation_data_filled.columns)
        
        stds_aligned[stds_aligned == 0] = 1.0 
        
        methylation_scaled = (methylation_data_filled - means_aligned) / stds_aligned
        
        nan_after_std = methylation_scaled.isnull().sum().sum()
        if nan_after_std > 0:
            if verbose:
                print(f"  ... Warning: {nan_after_std} sites are NaN after standardization (possible missing global mean/std), filling with 0.")
            methylation_scaled = methylation_scaled.fillna(0)
            
        if verbose:
            print(f" Standardization complete, data dimensions: {methylation_scaled.shape}")

    except Exception as e:
        print(f" Standardization failed: {e}")
        print(f"  Ensure mean/std file paths are correct ({mean_file}, {std_file})")
        print(f"  And ensure their CpG_ID format matches clock_file ({clock_file}).")
        return None

    # ========== 7. Calculate Weighted Score (Unchanged) ==========
    if verbose:
        print(f"\n Calculating weighted methylation score...")
    
    def calculate_age_score(sample_methylation, cpg_weights):
        """Calculate age score for a single sample"""
        score = 0
        common_indices = sample_methylation.index.intersection(cpg_weights.index)
        for cpg_id in common_indices:
            methylation_value = sample_methylation[cpg_id]
            weight = cpg_weights.loc[cpg_id, 'Coefficient']
            score += methylation_value * weight
        return score
    
    age_scores = []
    for sample_id in methylation_scaled.index:
        sample = methylation_scaled.loc[sample_id]
        score = calculate_age_score(sample, stubbs_matched)
        age_scores.append(score)
    
    age_scores = np.array(age_scores)
    
    if verbose:
        print(f" Calculation complete, score range: [{age_scores.min():.3f}, {age_scores.max():.3f}]")
    
    # ========== 8. Non-linear Transformation for Age Prediction (Unchanged) ==========
    if verbose:
        print(f"\n Applying non-linear transformation...")
    
    def predict_age(x):
        log_age = 0.1207 * (x**2) + 1.2424 * x + 2.5440
        age_weeks = np.exp(log_age)
        return age_weeks
    
    predicted_ages_weeks = predict_age(age_scores)
    predicted_ages_months = predicted_ages_weeks / 4.345 # Convert to months
    
    if verbose:
        print(f" Age prediction complete")
        if len(predicted_ages_weeks) > 0:
            print(f"  Predicted age range: [{predicted_ages_weeks.min():.1f}, "
                  f"{predicted_ages_weeks.max():.1f}] weeks")
        # ... (Other prints unchanged) ...
    
    # ========== 9. Organize Results (*** Correction Point ***) ==========
    results = pd.DataFrame({
        'Sample_ID': sample_ids,
        'Age_Score': age_scores,
        'Predicted_Age_Weeks': predicted_ages_weeks,
        'Predicted_Age_Months': predicted_ages_months,
        'Missing_CpGs': [missing_per_sample.get(sid, -1) for sid in sample_ids],
        # *** Correction - Address as -1 ***
        'Missing_Rate': [(missing_per_sample.get(sid, -1) / len(stubbs_all_cpgs) * 100) for sid in sample_ids]
    })
    
    results['Age_Valid'] = (
        (results['Predicted_Age_Weeks'] >= 0) & 
        (results['Predicted_Age_Weeks'] <= 41)
    )
    
    # ========== 10. Save Results (Unchanged) ==========
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)
        if verbose:
            print(f"\n Created output directory: {output_dir}")
    
    clock_basename = os.path.basename(clock_file)
    clock_name = os.path.splitext(clock_basename)[0]
    input_base = os.path.splitext(os.path.basename(input_file))[0]

    output_file = os.path.join(
        output_dir,
        f'Stubbs_predicted_ages_{clock_name}_{input_base}.csv'
    )
    results.to_csv(output_file, index=False)

    if verbose:
        print("\n" + "="*70)
        print(" Stubbs Clock Age Prediction Results")
        print(results.to_string(index=False))
        print("\n" + "="*70)
        print(f" Results saved to: {output_file}")
        # ... (Other prints unchanged) ...
    
    # ========== 11. Visualization (Unchanged) ==========
    if save_plot:
        _save_stubbs_plot(results, output_dir, clock_name, input_base, verbose)

    if verbose:
        print("\n" + "="*70)
        print(" Analysis Complete!")
        print("="*70)
    
    return results



# =============================================================================
# 6. Usage Example (Crucial Update)
# =============================================================================
if __name__ == "__main__":
    
    # --- 1. (One-time Job) Calculate and Save Mean/Std ---
    # (You need to uncomment this block, run it once, to create mean/std files)
    
    # print("--- Calculating and Saving Global Mean/Std (One-time Job) ---")
    # training_data_path = "./TrainingData_Babraham_Reizel_Cannon.txt" # <-- Ensure correct path
    # mean_save_path = "./stubbs_global_means.csv"
    # std_save_path = "./stubbs_global_stds.csv"
    
    # try:
    #      df_train = pd.read_csv(training_data_path, sep='\t', index_col=0)
    #      global_means = df_train.mean(axis=1)
    #      global_stds = df_train.std(axis=1)
        
    #      global_means.to_csv(mean_save_path, header=True, name="Mean")
    #      global_stds.to_csv(std_save_path, header=True, name="Std")
    #      print(f" Successfully created: {mean_save_path} and {std_save_path}")
    # except Exception as e:
    #      print(f" Failed to create mean/std files: {e}")
    #      print(f"  Ensure {training_data_path} exists")
    
    # print("--- Calculation Complete ---")


    # --- 2. (Main Run) Predict using Created Files ---
    
    # (New) Define Global Mean/Std File Paths
    MEAN_FILE_PATH = "./stubbs_global_means.csv"
    STD_FILE_PATH = "./stubbs_global_stds.csv"
    
    # Example 2: (New) Process entire directory containing .cov.gz files
    print("\n--- Example 2: Run (Directory) ---")
    
    # (!! Replace with your own paths !!)
    INPUT_DATA_PATH = '/path/to/your/cov_gz_directory/' 
    OUTPUT_DIR_PATH = '/path/to/your/output_directory/' 
    CLOCK_FILE_PATH = '/path/to/your/Stubbsclock.csv'

    results_dir = stubbs_age_prediction(
         input_file=INPUT_DATA_PATH,
         output_dir=OUTPUT_DIR_PATH,
         clock_file=CLOCK_FILE_PATH,
         mean_file=MEAN_FILE_PATH,  # <-- Pass mean
         std_file=STD_FILE_PATH,    # <-- Pass std
         save_plot=True,            # (Will generate a combined plot at the end)
         verbose=True
    )
    
    if results_dir is not None:
        print("\nReturned Results DataFrame (Directory Merged):")
        print(results_dir.head())
        print(f"\nMean predicted age: {results_dir['Predicted_Age_Weeks'].mean():.2f} weeks "
              f"({results_dir['Predicted_Age_Months'].mean():.2f} months)")
        print(f"Standard deviation: {results_dir['Predicted_Age_Weeks'].std():.2f} weeks")