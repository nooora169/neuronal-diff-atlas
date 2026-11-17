#!/bin/bash
#SBATCH --job-name=scdrs_sens
#SBATCH --cpus-per-task=8
#SBATCH --mem=128G
#SBATCH --time=12:00:00
# Example: scDRS sensitivity variants, one (variant x trait) per array task:
# task i -> variant (i-1)/T + 1 of VARIANTS_LIST, trait (i-1)%T + 1 of SENS_TRAITS, with
# T = number of traits. Submit with --array=1-<n variants x T>.
# Each line of VARIANTS_LIST is "<name> <.gs file> [keep file]", e.g.
#   top500   gs/variants/top500.gs
#   top2000  gs/variants/top2000.gs
#   noLD     gs/variants/noLD.gs
#   lineage  gs/magma10kb_top1000.gs  cells_on_lineage.csv
# (gene sets from genetics/magma/gene_set_variants.py; the keep file restricts scoring to a cell
# subset). Include a negative-control trait such as height in SENS_TRAITS: a variant only
# supports a result if the control stays null in the same groups.
# The scoring itself is scdrs_score.sbatch with GS / KEEP_FILE / OUT_DIR / TRAIT set here,
# so OBJ, GROUP_COLS, MODE, BATCH_COL etc. are passed the same way.
# Output: $SENS_DIR/<variant>/<trait>.*
#
#   export OBJ=... GROUP_COLS=... SENS_DIR=... VARIANTS_LIST=... SENS_TRAITS=...
#   sbatch --account=... --partition=... --array=1-<n*T> --export=ALL,CONFIG=... scdrs_sensitivity.sbatch
set -euo pipefail
source "${CONFIG:?set CONFIG to the path of your config.sh}"
items() { grep -v -e '^[[:space:]]*#' -e '^[[:space:]]*$' "$1"; }
item() { items "$2" | sed -n "${1}p"; }

: "${WORK:?}" "${REPO:?}" "${SENS_DIR:?}" "${VARIANTS_LIST:?}" "${SENS_TRAITS:?}"
T=$(items "$SENS_TRAITS" | wc -l | tr -d ' ')
i=$(( ${SLURM_ARRAY_TASK_ID:?run as an array job} - 1 ))
read -r NAME VGS VKEEP <<< "$(item $(( i / T + 1 )) "$VARIANTS_LIST")"
[ -n "${NAME:-}" ] && [ -n "${VGS:-}" ] || { echo "task $SLURM_ARRAY_TASK_ID: no variant" >&2; exit 1; }
case "$VGS" in /*) ;; *) VGS=$WORK/$VGS ;; esac
if [ -n "${VKEEP:-}" ]; then case "$VKEEP" in /*) ;; *) VKEEP=$WORK/$VKEEP ;; esac; fi
export TRAIT=$(item $(( i % T + 1 )) "$SENS_TRAITS")
export GS=$VGS KEEP_FILE=${VKEEP:-} OUT_DIR=$SENS_DIR/$NAME
echo "variant $NAME: gs $GS${KEEP_FILE:+, cells in $KEEP_FILE}"
exec bash "$REPO/hpc/slurm/scdrs_score.sbatch"
