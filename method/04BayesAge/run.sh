#!/bin/bash

# ==========================================
# BayesAge LOOCV Benchmark Execution Script
# ==========================================

# 1. Activate Environment
# source $(conda info --base)/etc/profile.d/conda.sh
# conda activate BayesAge_env

# 2. Set Path Variables (Modify these paths!)
# Input aggregated matrix (Beta Values, used for Step 1 filtering and Step 2 reference training)
INPUT_MATRIX="data/BayesAge_VaidyaLiver.csv"

# Raw Data Directory (Raw .cov/.txt files, used for Step 3 to extract Mc/Nc)
# Note: Ensure this directory contains files with SampleIDs in their filenames
RAW_DATA_DIR="data/VaidyaLiver_raw"

# Output Directory
OUTPUT_DIR="results/BayesAge"

# CPU Cores
CORES=16

# 3. Run Python Script
echo "Starting BayesAge LOOCV Pipeline..."
echo "Input: $INPUT_MATRIX"
echo "Raw Dir: $RAW_DATA_DIR"
echo "Output: $OUTPUT_DIR"

python method/04BayesAge/run_BayesAge.py \
  --input "$INPUT_MATRIX" \
  --raw_dir "$RAW_DATA_DIR" \
  --output_dir "$OUTPUT_DIR" \
  --cores $CORES

echo "BayesAge Pipeline Finished."