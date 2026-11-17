#!/bin/bash
#SBATCH --job-name=ldsc_h2cts
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=12:00:00
# S-LDSC --h2-cts (genetics/ldsc/h2cts.sh) for one trait against one .ldcts file per array task:
# task i -> trait (i-1)/L + 1 of TRAITS_LIST, .ldcts (i-1)%L + 1 of LDCTS_LIST, with
# L = number of .ldcts files. Submit with --array=1-<n traits x L>.
# Every group of an .ldcts file is tested in the same task (one regression per group).
# Output: $WORK/ldsc/results/<ldcts name>/<trait>.cell_type_results.txt (+ .log)
#
#   sbatch --account=... --partition=... --array=1-<n*L> --export=ALL,CONFIG=... ldsc_h2cts.sbatch
set -euo pipefail
source "${CONFIG:?set CONFIG to the path of your config.sh}"
items() { grep -v -e '^[[:space:]]*#' -e '^[[:space:]]*$' "$1"; }
item() { items "$2" | sed -n "${1}p"; }

: "${WORK:?}" "${REPO:?}" "${LDSC_PY2_BIN:?}" "${LDSC_REPO:?}" "${BASELINE:?}" "${WEIGHTS:?}" "${FRQ:?}"
TRAITS_LIST=${TRAITS_LIST:-$WORK/lists/traits.txt}
LDCTS_LIST=${LDCTS_LIST:-$WORK/lists/ldcts.txt}
L=$(items "$LDCTS_LIST" | wc -l | tr -d ' ')
i=$(( ${SLURM_ARRAY_TASK_ID:?run as an array job} - 1 ))
TRAIT=$(item $(( i / L + 1 )) "$TRAITS_LIST")
CTS=$(item $(( i % L + 1 )) "$LDCTS_LIST")
[ -n "$TRAIT" ] || { echo "task $SLURM_ARRAY_TASK_ID: no trait" >&2; exit 1; }
[ -s "$CTS" ] || { echo "task $SLURM_ARRAY_TASK_ID: empty or missing .ldcts '$CTS'" >&2; exit 1; }
SET=$(basename "$CTS" .ldcts)
OUT=$WORK/ldsc/results/$SET/$TRAIT
[ -s "$OUT.cell_type_results.txt" ] && { echo "$TRAIT x $SET: already done"; exit 0; }

site_setup
export PYTHONNOUSERSITE=1 PATH="$LDSC_PY2_BIN:$PATH"
export LDSC_REPO BASELINE WEIGHTS FRQ
echo "$TRAIT x $SET: $(items "$CTS" | wc -l | tr -d ' ') groups ($(date))"
bash "$REPO/genetics/ldsc/h2cts.sh" "$WORK/sumstats/$TRAIT.sumstats.gz" "$CTS" "$OUT"
echo "done $TRAIT x $SET ($(date))"
