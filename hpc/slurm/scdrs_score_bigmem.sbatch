#!/bin/bash
#SBATCH --job-name=scdrs_bigmem
#SBATCH --cpus-per-task=16
#SBATCH --mem=400G
#SBATCH --time=36:00:00
# scdrs_score.sbatch for a fetal-size panel (1.6 M cells): same variables, same outputs,
# one trait per array task. Submit to the large-memory partition
# (--partition=$PARTITION_BIGMEM). One trait took about 12 h; two traits in one job took
# about 22 h, so keep one trait per task. If the partition limits how many jobs one user
# can queue, throttle the array (e.g. --array=1-20%4).
#
#   export OBJ=... GROUP_COLS=cell_type,class,dissection,diss_class,region_group,age_pcw OUT_DIR=... BATCH_COL=chem BATCH_FILE=...
#   sbatch --account=... --partition=<bigmem> --array=1-<n traits>%4 --export=ALL,CONFIG=... scdrs_score_bigmem.sbatch
set -euo pipefail
source "${CONFIG:?set CONFIG to the path of your config.sh}"
: "${REPO:?}"
exec bash "$REPO/hpc/slurm/scdrs_score.sbatch"
