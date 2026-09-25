#!/bin/bash

# estiMAge execution script
echo "Starting estiMAge..."

Rscript method/03estiMAge/run_estiMAge.R \
  --input data/estiMAge_Gravina.csv \
  --output results/estiMAge/Gravina_estiMAge_prediction.csv \
  --tissue liver \
  --ref_dir method/03estiMAge/reference_models/

echo "Done."