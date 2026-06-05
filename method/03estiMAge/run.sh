#!/bin/bash

# estiMAge Benchmark Execution Script

# Example 1: Running for Liver
echo "--- Running Liver Benchmark ---"
Rscript method/03estiMAge/run_estiMAge.R \
  --input data/estiMAge_VaidyaLiver.csv \
  --output results/estiMAge/estiMAge_liver_prediction.csv \
  --tissue liver \
  --ref_dir method/03estiMAge/reference_models/

# Example 2: Running for Blood (Uncomment to run)
# echo "--- Running Blood Benchmark ---"
# Rscript method/03estiMAge/run_estiMAge.R \
#   --input data/estiMAge_scBlood.csv \
#   --output results/estiMAge_blood_prediction.csv \
#   --tissue blood \
#   --ref_dir method/03estiMAge/reference_models/

echo "estiMAge finished."