#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
worker="5_TWAS_Overlap/2_run_one_fusion.sh"
NPROC=14
TISSUES=(
  "Adipose_Subcutaneous"
  "Adipose_Visceral_Omentum"
  "Colon_Transverse"
  "Small_Intestine_Terminal_Ileum"
  "Brain_Hypothalamus"
  "Pituitary"
  "Adrenal_Gland"
  "Thyroid"
  "Pancreas"
  "Kidney_Cortex"
  "Liver"
  "Muscle_Skeletal"
  "Whole_Blood"
)
PHENOS=(hannum grimage phenoage proteome digestive endocrine hepatic immune metabolic)

for pheno in "${PHENOS[@]}"; do
  [[ -s "twas/sumstats/$pheno.sumstats" ]] || continue
  for tissue in "${TISSUES[@]}"; do
    for chr in {1..22}; do
      echo "$pheno $tissue $chr"
    done
  done
done | xargs -L 1 -P "$NPROC" bash "$worker"
