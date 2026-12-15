#!/bin/bash
set -euo pipefail

PHENO=$1
TISSUE=$2
CHR=$3

TWAS_DIR="${PWD}/twas"
FUSION_DIR=${TWAS_DIR}/fusion_twas-master
WEIGHTS_DIR=${TWAS_DIR}
REF_LD_PREFIX=${TWAS_DIR}/LDREF/1000G.EUR.
FUSION_SCRIPT=${FUSION_DIR}/FUSION.assoc_test.R
SUMSTATS=${TWAS_DIR}/sumstats/${PHENO}.sumstats
WEIGHTS_POS=${WEIGHTS_DIR}/GTExv8.EUR.${TISSUE}.pos

TISSUE_OUT=${TWAS_DIR}/res/${PHENO}/${TISSUE}
mkdir -p "${TISSUE_OUT}" || exit 1
OUTFILE=${TISSUE_OUT}/chr${CHR}.dat
LOGFILE=${TISSUE_OUT}/chr${CHR}.log
DONEFILE=${OUTFILE}.done
[[ -s "$OUTFILE" && -f "$DONEFILE" ]] && exit 0

cd "$FUSION_DIR" || exit 1
Rscript "${FUSION_SCRIPT}" \
  --sumstats "${SUMSTATS}" \
  --weights "${WEIGHTS_POS}" \
  --weights_dir "${WEIGHTS_DIR}" \
  --ref_ld_chr "${REF_LD_PREFIX}" \
  --chr "${CHR}" \
  --out "${OUTFILE}" \
  > "${LOGFILE}" 2>&1
[[ -s "$OUTFILE" ]] || exit 1
touch "$DONEFILE"
