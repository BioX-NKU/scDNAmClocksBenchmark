import pandas as pd
import numpy as np
import os
import sys
import argparse
from sklearn.linear_model import LassoCV
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import mean_squared_error, r2_score


def lasso_pipeline(train_data, test_file, output_dir, cv_folds=5, random_state=46, sample_col='sampleID', age_col='Age'):
    """
    train_data: 
    """
    os.makedirs(output_dir, exist_ok=True)
    print(f"--- Running Lasso Pipeline ---")

    # 1. loading training data
    if isinstance(train_data, pd.DataFrame):
        print("Using pre-processed training DataFrame.")
        train_df = train_data
    else:
        print(f"Loading training data from file: {train_data}")
        train_df = pd.read_csv(train_data)

    # 2. loading testing data
    print(f"Loading testing data: {test_file}")
    test_df = pd.read_csv(test_file, sep='\t')

    if age_col not in train_df.columns:
        raise ValueError(f"Training data must contain '{age_col}' column.")

    y_train = train_df[age_col].values
    X_train_all = train_df.drop(columns=[age_col])

    if age_col in test_df.columns:
        y_test = test_df[age_col].values
        X_test_all = test_df.drop(columns=[age_col])
        has_ground_truth = True
    else:
        X_test_all = test_df
        y_test = None
        has_ground_truth = False

    if sample_col in X_train_all.columns:
        X_train_all = X_train_all.set_index(sample_col)
    if sample_col in X_test_all.columns:
        X_test_all = X_test_all.set_index(sample_col)

    # 3. find common CpG
    common_cpg = list(set(X_train_all.columns).intersection(set(X_test_all.columns)))
    print(f"Common CpGs found: {len(common_cpg)}")
    
    if len(common_cpg) == 0:
        print("Error: No common CpGs found.")
        return

    X_train = X_train_all[common_cpg]
    X_test = X_test_all[common_cpg]

    # 4. standarlization
    scaler = StandardScaler()
    X_train_scaled = scaler.fit_transform(X_train)
    X_test_scaled = scaler.transform(X_test)

    # 5. training
    print(f"Training Lasso (CV={cv_folds})...")
    lasso = LassoCV(cv=cv_folds, random_state=random_state, n_jobs=-1)
    lasso.fit(X_train_scaled, y_train)

    # 6. testing
    y_pred = lasso.predict(X_test_scaled)

    # 7. evaluating
    if has_ground_truth:
        r2 = r2_score(y_test, y_pred)
        print(f"Lasso R2: {r2:.3f}")

    res_df = pd.DataFrame({"SampleID": X_test.index, "Predicted_Age": y_pred})
    out_file = os.path.join(output_dir, "Lasso_predictions.csv")
    res_df.to_csv(out_file, index=False)
    print(f"Saved to: {out_file}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument('--train', required=True, help="Path to raw GSE120132_liver.csv")
    parser.add_argument('--test', required=True)
    parser.add_argument('--out_dir', required=True)
    args = parser.parse_args()



    print("Processing raw training data (Transposing & Adding Age)...")
    
    try:

        liver_train_raw = pd.read_csv(args.train, index_col=0)
        

        liver_train_transposed = liver_train_raw.T
        

        age_values = [20.0] * 10 + [10.0] * 10 + [2.0] * 10
        

        if len(age_values) != liver_train_transposed.shape[0]:
            print(f"Warning: Age list length ({len(age_values)}) matches sample count ({liver_train_transposed.shape[0]})? Adjusting...")
        

        liver_train_transposed['Age'] = age_values[:liver_train_transposed.shape[0]]
        

        if 'Age' in liver_train_transposed.columns:
            age_col_data = liver_train_transposed.pop('Age')
            liver_train_transposed['Age'] = age_col_data
            

        liver_train1_df = liver_train_transposed.reset_index().rename(columns={'index': 'sampleID'})
        
        print("Training data processed successfully.")
        print(liver_train1_df.head()) 


        lasso_pipeline(liver_train1_df, args.test, args.out_dir)

    except Exception as e:
        print(f"Error during preprocessing: {e}")
        import traceback
        traceback.print_exc()
        sys.exit(1)