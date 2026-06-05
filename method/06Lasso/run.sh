#!/bin/bash
# --test data/Regression_VaidyaLiver.csv \
echo "Starting Lasso..."

python method/06Lasso/run_Lasso.py \
  --train method/06Lasso/reference_models/GSE120132_liver.csv \
  --test data/BayesAge_VaidyaLiver_raw.csv \
  --out_dir results/Lasso/
echo "Lasso Done."