#!/bin/bash
# Submit one stage of the pipeline, with the jobs inside it chained by --dependency=afterok.
# Run on the login node after filling in config.sh and the list files in $WORK/lists/.
#
#   export CONFIG=/path/to/hpc/config.sh
#   bash submit.sh munge                  # munge -> ldsc --h2 (QC); then drop failing traits from traits.txt
#   bash submit.sh magma                  # annotation + pval inputs -> 22 chromosomes per trait -> merge + gene sets
#   SET=bins bash submit.sh ldsc          # LD scores per gene list -> .ldcts -> --h2-cts per trait
#   bash submit.sh scdrs                  # [scoring object ->] scDRS per trait
#
# AFTER=<job id> makes the first job of a stage wait for another stage, e.g.
#   AFTER=$(bash submit.sh magma | tail -1) bash submit.sh scdrs
# Lists in $WORK/lists/ (one item per line, task i = line i): traits.txt (munged sumstats are
# $WORK/sumstats/<trait>.sumstats.gz), gene_lists.txt (marker files incl. the background
# markers.txt), ldcts.txt. Munge input: $WORK/prep/<trait>.tsv.gz with SNP A1 A2 P N and one
# of Z / BETA / LOG_ODDS / OR (optionally FRQ).
# Requested resources and measured run times per step: compute_resources.tsv.
# Account and partition go on the command line here because #SBATCH lines cannot expand
# variables. Every job skips work whose output already exists, so a stage can be
# resubmitted after a failure.
set -euo pipefail
source "${CONFIG:?export CONFIG=/path/to/your/config.sh}"
: "${ACCOUNT:?}" "${PARTITION:?}" "${WORK:?}" "${REPO:?}"
S=$REPO/hpc/slurm
L=$WORK/lists
mkdir -p "$WORK/logs"
count() { grep -c -v -e '^[[:space:]]*#' -e '^[[:space:]]*$' "$1" || true; }
sub() { sbatch --parsable --account="$ACCOUNT" --partition="${PART:-$PARTITION}" \
          --output="$WORK/logs/%x_%A_%a.out" --export=ALL,CONFIG="$CONFIG" "$@"; }
dep() { [ -n "${1:-}" ] && echo "--dependency=afterok:$1" || true; }

TRAITS_LIST=${TRAITS_LIST:-$L/traits.txt}
N=$(count "$TRAITS_LIST")
[ "$N" -gt 0 ] || { echo "no traits in $TRAITS_LIST" >&2; exit 1; }

case "${1:-}" in
  munge)
    a=$(sub --array=1-"$N" $(dep "${AFTER:-}") "$S/munge.sbatch")
    b=$(sub --array=1-"$N" $(dep "$a") "$S/ldsc_h2.sbatch")
    echo "munge $a -> h2 $b ($N traits); h2 logs in $WORK/ldsc/h2/"
    echo "$b" ;;
  magma)
    a=$(sub $(dep "${AFTER:-}") "$S/magma_prep.sbatch")
    b=$(sub --array=1-$((N * 22)) $(dep "$a") "$S/magma_bychr.sbatch")
    c=$(sub $(dep "$b") "$S/magma_merge.sbatch")
    echo "magma prep $a -> chromosomes $b ($N x 22) -> merge + gene sets $c"
    echo "$c" ;;
  ldsc)
    : "${SET:?name the annotation set, e.g. SET=bins}"
    GENE_LISTS=${GENE_LISTS:-$L/gene_lists.txt}; export GENE_LISTS
    export ANNOT_DIR=${ANNOT_DIR:-$WORK/ldsc/annots/$SET}
    export LDCTS_LIST=${LDCTS_LIST:-$L/ldcts.txt}
    CTS=$WORK/ldsc/$SET.ldcts
    touch "$LDCTS_LIST"; grep -qxF "$CTS" "$LDCTS_LIST" || echo "$CTS" >> "$LDCTS_LIST"
    G=$(count "$GENE_LISTS"); K=$(count "$LDCTS_LIST")
    a=$(sub --array=1-"$G" $(dep "${AFTER:-}") "$S/ldsc_annot.sbatch")
    b=$(sub $(dep "$a") --job-name=make_ldcts --time=00:10:00 --mem=1G \
          --wrap "bash $REPO/genetics/ldsc/make_ldcts.sh $ANNOT_DIR ${BG:-markers} > $CTS")
    c=$(sub --array=1-$((N * K)) $(dep "$b") "$S/ldsc_h2cts.sbatch")
    echo "LD scores $a ($G lists) -> $CTS $b -> h2-cts $c ($N traits x $K ldcts)"
    echo "$c" ;;
  scdrs)
    : "${OBJ:?}" "${GROUP_COLS:?}" "${OUT_DIR:?}"
    a=${AFTER:-}; built=""
    if [ -n "${H5AD:-}" ]; then      # build the scoring object first (needs H5AD CELLS ID_COL LABELS; OUT=$OBJ)
      export OUT=$OBJ
      if [ "${BIGMEM:-0}" = 1 ]; then   # the 1.66 M-cell build needed 300G and 8 h
        a=$(PART=${PARTITION_BIGMEM:?} sub --cpus-per-task=8 --mem=300G --time=08:00:00 $(dep "$a") "$S/scdrs_build.sbatch")
      else
        a=$(sub $(dep "$a") "$S/scdrs_build.sbatch")
      fi
      built="build $a -> "
    fi
    if [ "${BIGMEM:-0}" = 1 ]; then
      b=$(PART=${PARTITION_BIGMEM:?} sub --array=1-"$N%${MAX_PARALLEL:-4}" $(dep "$a") "$S/scdrs_score_bigmem.sbatch")
    else
      b=$(sub --array=1-"$N" $(dep "$a") "$S/scdrs_score.sbatch")
    fi
    echo "scDRS ${built}score $b ($N traits) -> $OUT_DIR"
    echo "$b" ;;
  *) echo "usage: submit.sh munge|magma|ldsc|scdrs" >&2; exit 1 ;;
esac
