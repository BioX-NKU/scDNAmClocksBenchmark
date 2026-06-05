#!/bin/bash
echo "Starting Thompson..."

python method/07Thompson/run_Thompson.py \
  --input data/estiMAge_VaidyaLiver.csv \
  --clock method/07Thompson/reference_models/Thompsonclock_mm10.csv \
  --out_dir results/Thompson/

echo "Thompson Done."

