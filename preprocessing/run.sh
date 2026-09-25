#!/bin/bash

echo "Preparing Gravina methylation matrix for estiMAge..."

python preprocessing/merge_methylation_data.py \
  --input data/Gravina_raw/ \
  --output data/ \
  --name Gravina

echo "Created: data/estiMAge_Gravina.csv"