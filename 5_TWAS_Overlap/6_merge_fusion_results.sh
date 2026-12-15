#!/bin/bash
set -uo pipefail

cd "$(dirname "$0")/.."
TWAS_DIR="${PWD}/twas"
RES_DIR=${TWAS_DIR}/res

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
  "Artery_Aorta"
  "Artery_Coronary"
  "Heart_Atrial_Appendage"
  "Brain_Cortex"
  "Lung"
  "Spleen"
)

PHENOS=(hannum grimage phenoage proteome digestive endocrine hepatic immune metabolic)

for pheno in "${PHENOS[@]}"; do
  pheno_dir=${RES_DIR}/${pheno}
  [ -d "$pheno_dir" ] || continue

  for tissue in "${TISSUES[@]}"; do
    tissue_dir=${pheno_dir}/${tissue}
    [ -d "$tissue_dir" ] || continue

    cd "$tissue_dir"
    MERGED=${pheno_dir}/FUSION_${pheno}_${tissue}_allchr.dat

    files=()
    for chr in {1..22}; do
      [[ -s "chr$chr.dat" ]] && files+=("chr$chr.dat")
    done
    if (( ${#files[@]} )); then
      awk 'NR == 1 || FNR > 1' "${files[@]}" > "$MERGED"
    fi
  done
done
