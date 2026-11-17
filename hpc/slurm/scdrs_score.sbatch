#!/bin/bash
#SBATCH --job-name=scdrs_score
#SBATCH --cpus-per-task=8
#SBATCH --mem=128G
#SBATCH --time=24:00:00
# scDRS with length-matched controls (genetics/scdrs/score_matched_controls.py), scoring and group
# analysis, one trait per array task (task i = line i of TRAITS_LIST; a line is a trait
# name in the .gs file). These resources cover panels up to ~830k cells. For a
# fetal-size panel (1.6 M cells) use scdrs_score_bigmem.sbatch, which runs this script
# with more memory.
#
# Variables (--export or the shell): OBJ (prefix of OBJ.h5ad / OBJ.cov from
# scdrs_build.sbatch), GROUP_COLS (comma-separated obs columns), OUT_DIR.
# Optional: GS (default $WORK/gs/magma10kb_top1000.gs), MODE (default fine), BATCH_COL
# (default dataset; none for single-batch panels), BATCH_FILE, OBS_FILE, KEEP_FILE, and
# TRAIT (score this trait instead of reading TRAITS_LIST).
# Output: $OUT_DIR/<trait>.score.gz, <trait>.scdrs_group.<column>, manifest_<mode>_<trait>.json
#
#   export OBJ=... GROUP_COLS=celltype,pt_bin OUT_DIR=...
#   sbatch --account=... --partition=... --array=1-<n traits> --export=ALL,CONFIG=... scdrs_score.sbatch
set -euo pipefail
source "${CONFIG:?set CONFIG to the path of your config.sh}"
items() { grep -v -e '^[[:space:]]*#' -e '^[[:space:]]*$' "$1"; }
item() { items "$2" | sed -n "${1}p"; }

: "${WORK:?}" "${REPO:?}" "${PY:?}" "${GENE_LOC:?}" "${OBJ:?}" "${GROUP_COLS:?}" "${OUT_DIR:?}"
TRAITS_LIST=${TRAITS_LIST:-$WORK/lists/traits.txt}
GS=${GS:-$WORK/gs/magma10kb_top1000.gs}
MODE=${MODE:-fine}
BATCH_COL=${BATCH_COL:-dataset}
if [ -z "${TRAIT:-}" ]; then
  TRAIT=$(item "${SLURM_ARRAY_TASK_ID:?run as an array job or set TRAIT}" "$TRAITS_LIST")
fi
[ -n "$TRAIT" ] || { echo "task ${SLURM_ARRAY_TASK_ID:-}: no trait" >&2; exit 1; }
ls "$OUT_DIR/$TRAIT".scdrs_group.* >/dev/null 2>&1 && { echo "$TRAIT -> $OUT_DIR: already done"; exit 0; }
[ -s "$GS" ] || { echo "no gene-set file $GS" >&2; exit 1; }

OPT=()
[ -n "${BATCH_FILE:-}" ] && OPT+=(--batch-file "$BATCH_FILE")
[ -n "${OBS_FILE:-}" ] && OPT+=(--obs-file "$OBS_FILE")
[ -n "${KEEP_FILE:-}" ] && OPT+=(--keep-file "$KEEP_FILE")
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
echo "$TRAIT: $(basename "$OBJ") mode $MODE, batch $BATCH_COL, groups $GROUP_COLS ($(date))"
"$PY" "$REPO/genetics/scdrs/score_matched_controls.py" --h5ad "$OBJ.h5ad" --cov "$OBJ.cov" \
  --gs "$GS" --gene-loc "$GENE_LOC" --mode "$MODE" --traits "$TRAIT" \
  --batch-col "$BATCH_COL" ${OPT[@]+"${OPT[@]}"} --groups "$GROUP_COLS" --out-dir "$OUT_DIR"
echo "done $TRAIT ($(date))"
