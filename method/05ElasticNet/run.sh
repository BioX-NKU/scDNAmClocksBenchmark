#!/bin/bash
echo "Starting ElasticNet..."

python method/05ElasticNet/run_ElasticNet.py \
  --train method/05ElasticNet/reference_models/GSE120132_liver.csv \
  --test data/Regression_VaidyaLiver.csv \
  --out_dir results/ElasticNet/
echo "ElasticNet Done."