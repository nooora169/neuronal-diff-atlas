#!/bin/bash
#SBATCH --job-name=munge
#SBATCH --cpus-per-task=1
#SBATCH --mem=48G
#SBATCH --time=03:00:00
# LDSC munge_sumstats.py for one GWAS per array task (task i = line i of TRAITS_LIST).
#
# Input:  $PREP_DIR/<trait>.tsv.gz, tab-separated, columns SNP A1 A2 P N, one signed column
#         (Z, BETA, LOG_ODDS or OR; A1 = effect allele) and optionally FRQ (effect-allele
#         frequency). Bring each downloaded file to this shape first (renaming and row
#         filtering only); the munge flags below are then the same for every trait.
# Output: $WORK/sumstats/<trait>.sumstats.gz (+ .log), HapMap3 SNPs only.
#
#   sbatch --account=... --partition=... --array=1-<n traits> --export=ALL,CONFIG=... munge.sbatch
set -euo pipefail
source "${CONFIG:?set CONFIG to the path of your config.sh}"
items() { grep -v -e '^[[:space:]]*#' -e '^[[:space:]]*$' "$1"; }
item() { items "$2" | sed -n "${1}p"; }

: "${WORK:?}" "${LDSC_REPO:?}" "${LDSC_PY2_BIN:?}" "${W_HM3_SNPLIST:?}"
TRAITS_LIST=${TRAITS_LIST:-$WORK/lists/traits.txt}
PREP_DIR=${PREP_DIR:-$WORK/prep}
OUT_DIR=$WORK/sumstats
TRAIT=$(item "${SLURM_ARRAY_TASK_ID:?run as an array job}" "$TRAITS_LIST")
[ -n "$TRAIT" ] || { echo "no line $SLURM_ARRAY_TASK_ID in $TRAITS_LIST" >&2; exit 1; }
[ -s "$OUT_DIR/$TRAIT.sumstats.gz" ] && { echo "$TRAIT: already munged"; exit 0; }
IN=$PREP_DIR/$TRAIT.tsv.gz
[ -s "$IN" ] || { echo "$TRAIT: no input $IN" >&2; exit 1; }
mkdir -p "$OUT_DIR"

# signed column and its null value, from the header
HDR=$(gzip -cd "$IN" | head -1 || true)     # || true: pipefail would see the SIGPIPE
has() { [[ $'\t'"$HDR"$'\t' == *$'\t'"$1"$'\t'* ]]; }
SIGNED=""
for c in Z:0 BETA:0 LOG_ODDS:0 OR:1; do has "${c%%:*}" && { SIGNED=${c/:/,}; break; }; done
[ -n "$SIGNED" ] || { echo "$TRAIT: no Z, BETA, LOG_ODDS or OR column" >&2; exit 1; }
FRQ_ARG=(); has FRQ && FRQ_ARG=(--frq FRQ)

site_setup
export PYTHONNOUSERSITE=1 PATH="$LDSC_PY2_BIN:$PATH"
echo "$TRAIT: signed $SIGNED ($(date))"
python "$LDSC_REPO/munge_sumstats.py" --sumstats "$IN" --out "$OUT_DIR/$TRAIT" \
  --snp SNP --a1 A1 --a2 A2 --signed-sumstats "$SIGNED" --p P --N-col N ${FRQ_ARG[@]+"${FRQ_ARG[@]}"} \
  --merge-alleles "$W_HM3_SNPLIST" --chunksize 500000
echo "done $TRAIT ($(date))"
