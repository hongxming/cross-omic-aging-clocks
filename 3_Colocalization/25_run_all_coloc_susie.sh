#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p logs

for script in 3_Colocalization/*_susie.R; do
  name=$(basename "$script" .R)
  Rscript "$script" > "logs/$name.log" 2>&1
done
