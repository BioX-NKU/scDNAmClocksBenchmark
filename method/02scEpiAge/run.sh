#!/bin/bash

# scEpiAge execution script
echo "Starting scEpiAge..."

Rscript method/02scEpiAge/run_scEpiAge.R \
  --input data/Gravina_raw/ \
  --output results/scEpiAge/Gravina_scEpiAge_prediction.txt \
  --tissue liver \
  --ref_dir method/02scEpiAge/reference_models/

echo "Done."