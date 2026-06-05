#!/bin/bash
echo "Starting Stubbs..."

python method/08Stubbs/run_Stubbs.py \
  --input data/estiMAge_VaidyaLiver.csv \
  --out_dir results/Stubbs/ \
  --clock method/08Stubbs/reference_models/Stubbsclock.csv \
  --mean method/08Stubbs/reference_models/stubbs_global_means_mm10.csv \
  --std method/08Stubbs/reference_models/stubbs_global_stds_mm10.csv

echo "Stubbs Done."