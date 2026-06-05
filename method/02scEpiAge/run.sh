#!/bin/bash

# scEpiAge Execution Script
echo "Starting scEpiAge..."

Rscript method/02scEpiAge/run_scEpiAge.R \
  --input data/VaidyaLiver_raw/ \
  --output results/scEpiAge/scEpiAge_prediction.txt \
  --tissue liver \
  --ref_dir method/02scEpiAge/reference_models/

echo "Done."

  