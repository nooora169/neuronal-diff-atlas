#!/bin/bash
# Stratified LDSC cell-type-specific test (ldsc.py --h2-cts) for one munged GWAS
# against every group in an .ldcts file, conditioning on the baseline model.
#
#   LDSC_REPO=ldsc BASELINE=1000G_EUR_Phase3_baseline/baseline. WEIGHTS=weights_hm3_no_hla/weights. \
#   FRQ=1000G_Phase3_frq/1000G.mac5eur. bash h2cts.sh scz.sumstats.gz bins.ldcts results/bins/scz
#
# Writes <out prefix>.cell_type_results.txt and .log.
set -euo pipefail
SUMSTATS=${1:?usage: h2cts.sh <sumstats.gz> <ldcts> <out prefix>}
LDCTS=${2:?usage: h2cts.sh <sumstats.gz> <ldcts> <out prefix>}
OUT=${3:?usage: h2cts.sh <sumstats.gz> <ldcts> <out prefix>}
: "${LDSC_REPO:?set LDSC_REPO to a clone of github.com/bulik/ldsc}"
: "${BASELINE:?set BASELINE to the baseline LD score prefix}"
: "${WEIGHTS:?set WEIGHTS to the regression weight prefix}"
: "${FRQ:?set FRQ to the 1000G allele frequency prefix}"
[ -s "$OUT.cell_type_results.txt" ] && { echo "exists: $OUT.cell_type_results.txt"; exit 0; }
mkdir -p "$(dirname "$OUT")"
python "$LDSC_REPO/ldsc.py" --h2-cts "$SUMSTATS" --ref-ld-chr "$BASELINE" --w-ld-chr "$WEIGHTS" \
  --ref-ld-chr-cts "$LDCTS" --overlap-annot --frqfile-chr "$FRQ" --print-coefficients --out "$OUT"
