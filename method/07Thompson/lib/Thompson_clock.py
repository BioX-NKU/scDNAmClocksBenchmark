import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import os


def thompson_age_prediction(input_file, 
                            output_dir, 
                            clock_file,
                            save_plot=True,
                            verbose=True):
    """
    Predict mouse age using the Thompson DNA Methylation Clock.
    
    Parameters:
    -----------
    input_file : str
        Path to the input CSV file. Must contain a 'Position' column and columns with sample methylation data.
        Methylation values should be in Beta value format (0-1).
    
    output_dir : str
        Path to the output directory.
    
    clock_file : str, optional
        Path to the Thompson clock model file.
    
    save_plot : bool, optional
        Whether to save visualization plots. Default is True.
    
    verbose : bool, optional
        Whether to print detailed information. Default is True.
    
    Returns:
    --------
    results : pd.DataFrame
        DataFrame containing the following columns:
        - Sample_ID: Sample ID
        - Predicted_Age_Months: Predicted age in months
        - Predicted_Age_Weeks: Predicted age in weeks
        - Missing_CpGs: Number of missing CpG sites
        - Missing_Rate: Missing rate (%)
        - Age_Valid: Whether the predicted age is within the valid range (0-40 months)
    
    Examples:
    ---------
    # Basic usage
    >>> results = thompson_age_prediction(
    ...     input_file='/path/to/liver_data.csv',
    ...     output_dir='/path/to/output/'
    ... )
    
    # Use a custom model file
    >>> results = thompson_age_prediction(
    ...     input_file='/path/to/blood_data.csv',
    ...     output_dir='/path/to/output/',
    ...     clock_file='/path/to/custom_clock.csv'
    ... )
    
    # Do not save plots and suppress detailed output
    >>> results = thompson_age_prediction(
    ...     input_file='/path/to/data.csv',
    ...     output_dir='/path/to/output/',
    ...     save_plot=False,
    ...     verbose=False
    ... )
    
    Notes:
    ------
    - Input data must be in mm9 reference genome coordinates.
    - Methylation values should be Beta values (0-1 range).
    - The Thompson model was trained on RRBS data and is best suited for RRBS sequencing data.
    - Valid prediction age range: 0-40 months.
    """
    # ========== Extract suffix simply ==========
    # Directly find mm9, mm10, etc. from the filename
    filename = os.path.basename(clock_file).lower()
    
    if 'mm9' in filename:
        suffix = 'mm9'
    elif 'mm10' in filename:
        suffix = 'mm10'
    elif 'hg19' in filename:
        suffix = 'hg19'
    elif 'hg38' in filename:
        suffix = 'hg38'
    else:
        suffix = 'unknown'

        
    if verbose:
        print("="*70)
        print("Thompson DNA Methylation Clock - Age Prediction")
        print("="*70)
        print(f"Input file: {input_file}")
        print(f"Output directory: {output_dir}")
        print(f"Model file: {clock_file}")
        print("="*70 + "\n")
    
    # ========== 1. Load Data ==========
    try:
        data = pd.read_csv(input_file)
        if verbose:
            print(f" Successfully loaded test data")
            print(f"   Data dimensions: {data.shape}")
        
        if 'Position' not in data.columns:
            raise ValueError("Input data must contain a 'Position' column!")
    except Exception as e:
        print(f" Failed to load data: {e}")
        return None
    
    try:
        Thompson_mm9 = pd.read_csv(clock_file)
        if verbose:
            print(f" Successfully loaded Thompson clock")
            print(f"   Model contains {len(Thompson_mm9)} rows")
    except Exception as e:
        print(f" Failed to load model: {e}")
        return None
    
    # ========== 2. Prepare Data ==========
    # Ensure CpG_ID format consistency
    data['CpG_ID'] = data['Position'].astype(str)
    Thompson_mm9['CpG_ID'] = Thompson_mm9['CpG_ID'].astype(str)
    
    # Extract intercept term
    intercept_row = Thompson_mm9[Thompson_mm9['CpG_ID'] == 'Intercept']
    thompson_intercept = intercept_row['Coefficient'].values[0] if len(intercept_row) > 0 else 0
    
    if verbose:
        print(f"\n Intercept = {thompson_intercept:.4f}")
    
    # Keep only CpG sites (exclude intercept)
    cpg_thompson = Thompson_mm9[Thompson_mm9['CpG_ID'] != 'Intercept'].copy()
    
    if verbose:
        print(f" Thompson clock contains {len(cpg_thompson)} CpG sites (excluding intercept)")
    
    # Get sample column names
    sample_columns = [col for col in data.columns if col not in ['Position', 'CpG_ID']]
    
    if verbose:
        print(f" Test data contains {len(sample_columns)} samples")
    
    # Merge data
    merged_data_thompson = cpg_thompson[['CpG_ID', 'Coefficient']].merge(
        data[['CpG_ID'] + sample_columns], 
        on='CpG_ID', 
        how='left'
    )
    
    # ========== 3. Statistics on Matches ==========
    matched_cpgs = merged_data_thompson['CpG_ID'].isin(data['CpG_ID']).sum()
    
    if verbose:
        print(f"\n Found {matched_cpgs}/{len(cpg_thompson)} matching CpG sites in test data")
        print(f"   Missing {len(cpg_thompson) - matched_cpgs} CpG sites")
        
        # Find missing CpG sites
        missing_cpgs = cpg_thompson[~cpg_thompson['CpG_ID'].isin(data['CpG_ID'])]['CpG_ID'].tolist()
        if missing_cpgs:
            print(f" Unmatched CpG sites: {missing_cpgs[:5]}{'...' if len(missing_cpgs) > 5 else ''}")
        
        # Check match rate
        if matched_cpgs < len(cpg_thompson) * 0.8:
            print(f" Warning: Match rate is only {matched_cpgs/len(cpg_thompson)*100:.1f}%")
    
    # ========== 4. Missing Value Analysis and Imputation ==========
    if verbose:
        print("\n Missing Value Analysis:")
    
    # Count missing values per sample
    missing_per_sample = merged_data_thompson[sample_columns].isna().sum(axis=0)
    
    if verbose:
        print(f"   Missing CpG sites per sample:")
        for sample, missing_count in missing_per_sample.items():
            print(f"     {sample}: {missing_count}/{len(cpg_thompson)} "
                  f"({missing_count/len(cpg_thompson)*100:.1f}%)")
    
    # Impute missing values (using the mean of each site across all samples)
    if verbose:
        print("\n Applying missing value imputation strategy...")
    
    for col in sample_columns:
        mean_val = merged_data_thompson[col].mean()
        if pd.isna(mean_val):
            # If a sample is entirely missing, use global mean
            global_mean = merged_data_thompson[sample_columns].mean().mean()
            merged_data_thompson[col] = merged_data_thompson[col].fillna(global_mean)
            if verbose:
                print(f"   Sample {col} is entirely missing, filling with global mean {global_mean:.3f}")
        else:
            merged_data_thompson[col] = merged_data_thompson[col].fillna(mean_val)
    
    if verbose:
        print(f" Missing values imputed with mean")
    
    # Verify no missing values after imputation
    assert merged_data_thompson[sample_columns].isna().sum().sum() == 0, " Still missing values after imputation!"
    
    # ========== 5. Calculate Predicted Age ==========
    if verbose:
        print("\n Calculating DNA methylation age...")
    
    # Extract coefficients and methylation matrix
    coefficients = merged_data_thompson['Coefficient'].values
    methylation_matrix = merged_data_thompson[sample_columns].values
    
    # Calculate weighted sum: Age (months) = Intercept + Σ(Coefficient × Methylation)
    weighted_sums = np.dot(coefficients, methylation_matrix)
    predicted_ages_months = thompson_intercept + weighted_sums
    
    if verbose:
        print(f" Age prediction complete")
        print(f"   Predicted age range: [{predicted_ages_months.min():.2f}, "
              f"{predicted_ages_months.max():.2f}] months")
        print(f"   Mean predicted age: {predicted_ages_months.mean():.2f} months")
        print(f"   Standard deviation of predicted age: {predicted_ages_months.std():.2f} months")
    
    # ========== 6. Organize Results ==========
    results_thompson = pd.DataFrame({
        'Sample_ID': sample_columns,
        'Predicted_Age_Months': predicted_ages_months,
        'Predicted_Age_Weeks': predicted_ages_months * 4.33,
        'Missing_CpGs': missing_per_sample.values,
        'Missing_Rate': (missing_per_sample.values / len(cpg_thompson) * 100).round(2)
    })
    
    # Flag outliers
    results_thompson['Age_Valid'] = (
        (results_thompson['Predicted_Age_Months'] >= 0) & 
        (results_thompson['Predicted_Age_Months'] <= 40)
    )
    
    # ========== 7. Save Results ==========
    # Ensure output directory exists
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)
        if verbose:
            print(f"\n Created output directory: {output_dir}")
    
    # Use input filename as suffix
    input_base = os.path.splitext(os.path.basename(input_file))[0]
    # e.g. liver_sc_whole_outjoin_reverse_30p
#     output_file = os.path.join(output_dir, f'Thompson_predicted_ages_{suffix}.csv')
    output_file = os.path.join(
        output_dir,
        f'Thompson_predicted_ages_{suffix}_{input_base}.csv'
    )

    results_thompson.to_csv(output_file, index=False)
    
    if verbose:
        print("\n" + "="*70)
        print(" Thompson Clock Age Prediction Results")
        print("="*70)
        print(results_thompson.to_string(index=False))
        
        print("\n" + "="*70)
        print(f" Results saved to: {output_file}")
        
        # Check outliers
        invalid_count = (~results_thompson['Age_Valid']).sum()
        if invalid_count > 0:
            print(f" {invalid_count} samples have predicted ages outside valid range (0-40 months)")
        
        # Check high missing rate samples
        high_missing = results_thompson[results_thompson['Missing_Rate'] > 20]
        if len(high_missing) > 0:
            print(f" {len(high_missing)} samples have missing rate over 20%, prediction may be inaccurate")
            print("\nHigh missing rate samples:")
            print(high_missing[['Sample_ID', 'Missing_Rate', 'Predicted_Age_Months']].to_string(index=False))
    
    # ========== 8. Visualization ==========
    if save_plot:
        fig, axes = plt.subplots(1, 2, figsize=(14, 5))
        
        # Left plot: Predicted age bar chart (months)
        bars = axes[0].bar(range(len(results_thompson)), 
                           results_thompson['Predicted_Age_Months'], 
                           color='steelblue', alpha=0.7)
        
        # Mark outliers in red
        for i, valid in enumerate(results_thompson['Age_Valid']):
            if not valid:
                bars[i].set_color('red')
        
        axes[0].set_xlabel('Sample Index', fontsize=11)
        axes[0].set_ylabel('Predicted Age (Months)', fontsize=11)
        axes[0].set_title('Thompson Clock Age Predictions', fontsize=12, fontweight='bold')
        axes[0].grid(axis='y', alpha=0.3)
        
        # Right plot: Age distribution histogram
        axes[1].hist(results_thompson['Predicted_Age_Months'], bins=15, 
                     color='coral', alpha=0.7, edgecolor='black')
        axes[1].axvline(x=results_thompson['Predicted_Age_Months'].mean(), 
                        color='red', linestyle='--', 
                        label=f'Mean: {results_thompson["Predicted_Age_Months"].mean():.1f} months')
        axes[1].set_xlabel('Predicted Age (Months)', fontsize=11)
        axes[1].set_ylabel('Frequency', fontsize=11)
        axes[1].set_title('Age Distribution', fontsize=12, fontweight='bold')
        axes[1].legend()
        axes[1].grid(axis='y', alpha=0.3)
        
        plt.tight_layout()
        
        # Save plot
#         plot_path = os.path.join(output_dir, 'Thompson_age_predictions.png')
#         plt.savefig(plot_path, dpi=300, bbox_inches='tight')
        
#         if verbose:
#             print(f" Visualization saved to: {plot_path}")
        
#         plt.close()
    
    if verbose:
        print("\n" + "="*70)
        print(" Analysis Complete!")
        print("="*70)
    
    return results_thompson


# ========== Convenience Functions ==========
def predict_liver_age(input_file=None, output_dir=None, **kwargs):
    """
    Convenience function for liver data
    
    Parameters:
    -----------
    input_file : str, optional
        Input file path, defaults to preset liver path
    output_dir : str, optional
        Output directory, defaults to preset liver path
    **kwargs : 
        Other arguments passed to thompson_age_prediction
    
    Returns:
    --------
    results : pd.DataFrame
        Prediction results
    """
    if input_file is None:
        input_file = "data/estiMAge_VaidyaLiver.csv"
    if output_dir is None:
        output_dir = "results/Thompson/"
    
    return thompson_age_prediction(input_file, output_dir, **kwargs)



# ========== Usage Examples ==========
if __name__ == "__main__":
    # Example 1: Use full paths
    results = thompson_age_prediction(
        input_file='data/estiMAge_VaidyaLiver.csv',
        output_dir='results/Thompson/'
    )
    
    # Example 2: Use convenience function - liver
    # results = predict_liver_age()
    
    # Example 3: Use convenience function - blood
    # results = predict_blood_age()
    
    # Example 4: Use custom arguments
    # results = thompson_age_prediction(
    #     input_file='/path/to/your/data.csv',
    #     output_dir='/path/to/output/',
    #     save_plot=False,  # Do not save plot
    #     verbose=False     # Do not show detailed info
    # )
    
    # Use returned results
    if results is not None:
        print("\nReturned Results DataFrame:")
        print(results.head())
        
        # Further process results
        print(f"\nMean predicted age: {results['Predicted_Age_Months'].mean():.2f} months")
        print(f"Standard deviation: {results['Predicted_Age_Months'].std():.2f} months")