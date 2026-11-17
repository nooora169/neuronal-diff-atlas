# SLURM templates

Job scripts for running the genetics steps (`../genetics/ldsc`, `../genetics/magma`, `../genetics/scdrs`) on a
SLURM cluster. They hold no site-specific paths: everything comes from `config.sh`.
`compute_resources.tsv` lists the resources each step requested and how long the runs took.

## Setup

Copy `config.example.sh` to `config.sh` and fill in the account, partitions, the two
Python environments (Python 3 for scDRS and the helper scripts, Python 2 for LDSC),
the MAGMA binary, the reference files and two directories: `REPO` (this repository)
and `WORK` (where inputs, outputs and logs go). If the compute nodes need a module
for bedtools or anything else, put the command in `site_setup` in the same file.

Then point the jobs at it:

```bash
export CONFIG=/path/to/hpc/config.sh
```

Run `../genetics/scdrs/patch_scdrs_numpy2.sh "$PY"` once if the scDRS environment has
NumPy 2 or later.

## Lists

Array jobs read plain text lists in `$WORK/lists/`, one item per line (blank lines
and lines starting with `#` are ignored). Task i takes line i, so do not reorder a
list between submissions.

- `traits.txt`: trait names. Munged sumstats are `$WORK/sumstats/<trait>.sumstats.gz`,
  and the same names are the trait names in the scDRS `.gs` file.
- `gene_lists.txt`: paths of the gene lists from `../genetics/ldsc/select_markers.py`,
  including the background list `markers.txt`.
- `ldcts.txt`: paths of `.ldcts` files. `submit.sh ldsc` adds the one it builds.

The munge step expects `$WORK/prep/<trait>.tsv.gz` with columns SNP, A1 (effect
allele), A2, P, N, one of Z, BETA, LOG_ODDS or OR, and optionally FRQ. Getting each
downloaded GWAS into that shape is renaming and row filtering only, and differs per
file, so it is left to the user.

## Run order

`submit.sh` submits one stage at a time and chains the jobs inside it with
`--dependency=afterok`. Account and partition are passed on the sbatch command line,
because `#SBATCH` lines cannot expand variables.

```bash
bash submit.sh munge             # munge.sbatch -> ldsc_h2.sbatch
#   read $WORK/ldsc/h2/*.log and remove traits with too little signal from traits.txt
bash submit.sh magma             # magma_prep -> magma_bychr (traits x 22) -> magma_merge (+ gene sets)
SET=bins bash submit.sh ldsc     # ldsc_annot (per gene list) -> make_ldcts -> ldsc_h2cts (traits x .ldcts)

export OBJ=$WORK/scdrs/inputs/cortex2d GROUP_COLS=celltype,pt_bin OUT_DIR=$WORK/scdrs/out/cortex2d
export H5AD=/path/to/raw_counts.h5ad CELLS=cells.csv.gz ID_COL=cell_id LABELS=celltype,pt_bin,dataset
bash submit.sh scdrs             # scdrs_build -> scdrs_score (one trait per task)
```

The magma and ldsc stages are independent of each other. The scDRS stage needs the
gene sets from the magma stage; `AFTER=<job id>` makes a stage wait for another one.
Leave `H5AD` unset to score an object that already exists, and set `BIGMEM=1` for a
panel of more than about a million cells (`scdrs_score_bigmem.sbatch` on
`PARTITION_BIGMEM`). For other batch settings set `BATCH_COL` (`none` for a single
batch), `BATCH_FILE` or `OBS_FILE` before submitting; they are passed through to
`../genetics/scdrs/score_matched_controls.py`.

`scdrs_sensitivity.sbatch` is an example for the sensitivity runs (gene-set size,
regions of long-range LD removed, a cell subset), submitted directly with `sbatch`;
its header shows the list format.

Each job checks for its output first and exits if it is there, so a stage can be
resubmitted after a failure or a timeout and only the missing tasks do work. Logs go
to `$WORK/logs/`.

## Compute resources

`compute_resources.tsv` lists, per step, the cpus, memory and wall time the
jobs requested and the measured run time. Measured run times are wall-clock
times from the scDRS run manifests (`elapsed_s`) and from the `Total time
elapsed` line of the LDSC logs, on a CSC (Finland) SLURM cluster. Steps without
a local record are marked "not recorded". Hours are rounded to one decimal.

scDRS times are for `--mode fine` unless the step says otherwise. The cortex
panels were scored with all 15 traits in one process and larger panels with one
trait per job; the templates run one trait per task at 8 cpus and 128G, which
covered every panel up to 830k cells.

Problems we hit, now handled by the templates:

- MAGMA: one gene-analysis job per trait (2 cpus, 16G, 2 h) was enough for most
  GWAS, but height stopped inside the gene analysis at the time limit. Running every
  trait as 22 chromosome jobs and merging avoids this. The annotation and the pval
  inputs are built once beforehand, so the 22 tasks of a trait do not race for them.
- scDRS 1.0.2 with NumPy 2: the group heterogeneity test fails on three lines in
  `scdrs/method.py` (installed package). Run `genetics/scdrs/patch_scdrs_numpy2.sh` once in the environment
  (scoring itself is unaffected).
- Above about 800k cells, scoring several traits and running the downstream group
  analysis in one process stalled in swap. One trait per job avoids it.
- The fetal panel (1.66 M cells) needs the large-memory partition (400G). One trait took
  about 12 h and two traits about 22 h, so the template runs one per task. That partition also
  capped how many jobs one user could queue, so the array is throttled (`%4`).
- LDSC jobs that wrote one shared `.ldcts` file from every array task raced. The
  templates read `.ldcts` files written once by `genetics/ldsc/make_ldcts.sh`.
