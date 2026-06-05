#!/bin/bash

RAW_DATA_DIR="data/VaidyaLiver_raw"   
META_FILE="data/VaidyaLiver_raw/liver_meta.csv"   
OUTPUT_DIR="data"                     

# === 1. merge data (Inner & Outer) ===
echo "Step 1: Merging .cov.gz files..."
python preprocessing/merge_methylation_data.py \
  --input "$RAW_DATA_DIR" \
  --output "$OUTPUT_DIR" \
  --method both

DATASET_NAME=$(basename "$RAW_DATA_DIR")
echo "estiMAge Input Matrix: $OUTPUT_DIR/estiMAge_${DATASET_NAME}.csv"

# === 2. BayesAge input data ===
echo "Step 2: Preparing BayesAge input..."
python preprocessing/merge_data_addage.py \
  --input "$OUTPUT_DIR/BayesAge_${DATASET_NAME}.csv" \
  --metadata "$META_FILE" \
  --output "$OUTPUT_DIR/BayesAge_${DATASET_NAME}.csv" \
  --sample-col "sample_id" \
  --age-col "age_month"

echo "BayesAge and Regression Input Matrix: $OUTPUT_DIR/BayesAge_${DATASET_NAME}.csv"
echo "Done! Files are ready."
# BayesAge Input: results/final_input/BayesAge_${DATASET_NAME}.csv
# estiMAge Input: results/step1_matrix/estiMAge_${DATASET_NAME}.csv