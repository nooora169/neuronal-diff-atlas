#!/bin/bash
#SBATCH --job-name=scdrs_build
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
#SBATCH --time=04:00:00
# scDRS scoring object (genetics/scdrs/build_scoring_object.py) for one panel: raw counts of the
# selected cells, kNN graph, covariate file and manifest. The source h5ad is read backed
# and in chunks, so memory follows the subset, not the source object.
# These resources are for panels up to ~200k cells. For larger panels override on the
# command line, e.g. 830k cells: --cpus-per-task=8 --mem=200G --time=06:00:00;
# 1.66 M cells: --partition=$PARTITION_BIGMEM --cpus-per-task=8 --mem=300G --time=08:00:00.
#
# Variables (--export): H5AD (raw-count source), CELLS (csv with ID_COL + label columns),
# ID_COL, LABELS (comma-separated), OUT (output prefix); optional OBS_ID_COL.
# Output: $OUT.h5ad, $OUT.cov, $OUT.json
#
#   sbatch --account=... --partition=... \
#     --export=ALL,CONFIG=...,H5AD=...,CELLS=...,ID_COL=cell_id,LABELS=celltype,pt_bin,dataset,OUT=... \
#     scdrs_build.sbatch
#   (--export splits on commas: for several LABELS, export LABELS in the shell instead and use --export=ALL)
set -euo pipefail
source "${CONFIG:?set CONFIG to the path of your config.sh}"
: "${REPO:?}" "${PY:?}" "${H5AD:?}" "${CELLS:?}" "${ID_COL:?}" "${LABELS:?}" "${OUT:?}"
if [ -s "$OUT.h5ad" ] && [ -s "$OUT.cov" ]; then echo "$OUT: already built"; exit 0; fi
OBS_ARG=(); [ -n "${OBS_ID_COL:-}" ] && OBS_ARG=(--obs-id-col "$OBS_ID_COL")
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1} NUMBA_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
mkdir -p "$(dirname "$OUT")"
"$PY" "$REPO/genetics/scdrs/build_scoring_object.py" --h5ad "$H5AD" --cells "$CELLS" --id-col "$ID_COL" \
  ${OBS_ARG[@]+"${OBS_ARG[@]}"} --labels "$LABELS" --out "$OUT"
