python method/01scAge/run_scAge.py \
  --input data/Gravina_raw/ \
  --ref method/01scAge/reference_models/Thompson_Liver_BL6.tsv.gz \
  --output results/scAge/Gravina_scAge_prediction.tsv \
  --cores 1 \
  --selection_mode percentile \
  --cpg_param 1