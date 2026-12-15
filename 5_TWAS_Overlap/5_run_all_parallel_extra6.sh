#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
worker="5_TWAS_Overlap/4_run_one_fusion_extra6.sh"
NPROC=${NPROC:-14}
TISSUES=(Artery_Aorta Artery_Coronary Heart_Atrial_Appendage Brain_Cortex Lung Spleen)
PHENOS=(hannum grimage phenoage proteome digestive endocrine hepatic immune metabolic)

touch twas/fusion_twas-master/.here
if [[ ${1:-} == --check-only ]]; then
  (cd twas/fusion_twas-master && Rscript FUSION.assoc_test.R --help >/dev/null)
  exit 0
fi

for pheno in "${PHENOS[@]}"; do
  for tissue in "${TISSUES[@]}"; do
    for chr in {1..22}; do
      echo "$pheno $tissue $chr"
    done
  done
done | xargs -L 1 -P "$NPROC" bash "$worker"
