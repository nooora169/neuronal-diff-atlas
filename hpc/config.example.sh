# Site settings for the SLURM templates in hpc/slurm/.
# Copy to config.sh, fill in every value, and pass its path to the jobs as CONFIG:
#   cp hpc/config.example.sh hpc/config.sh
#   export CONFIG=$PWD/hpc/config.sh
# The job scripts source this file and stop if a value they need is empty.
# Reference files are GRCh37 throughout (1000G EUR, NCBI37.3, HapMap3).

# --- scheduler: used by submit.sh on the sbatch command line -------------------------
export ACCOUNT=""            # billing account / project
export PARTITION=""          # standard partition (jobs up to 128 GB and 24 h)
export PARTITION_BIGMEM=""   # large-memory partition (400 GB, 36 h; fetal-size scDRS)

# --- software ------------------------------------------------------------------------
# Python 3 environment with scdrs 1.0.2 (run genetics/scdrs/patch_scdrs_numpy2.sh once if it has
# NumPy >= 2), scanpy, anndata, pandas, statsmodels, h5py
export PY=""                 # e.g. /path/to/env/bin/python
export SCDRS="${PY:+$(dirname "$PY")/scdrs}"   # scdrs CLI of the same environment
# LDSC is Python 2: the bin directory of its own environment, put first on PATH by the LDSC jobs
export LDSC_PY2_BIN=""       # e.g. /path/to/ldsc_env/bin
export LDSC_REPO=""          # clone of github.com/bulik/ldsc
export MAGMA=""              # MAGMA v1.10 binary

# Anything the compute node needs before LDSC runs, e.g. a module that puts bedtools on
# PATH (make_annot.py calls it). Leave as is if nothing is needed.
site_setup() { :; }

# --- LDSC reference files ------------------------------------------------------------
export GENE_COORD=""         # gene coordinates, GENE CHR START END (e.g. Gene2Pos_mod.ldscRef)
export PLINK=""              # 1000G EUR Phase 3 plink prefix, e.g. .../1000G.EUR.QC.
export HM3=""                # HapMap3 SNP list prefix, e.g. .../hm.
export BASELINE=""           # baseline LD score prefix, e.g. .../baseline.
export WEIGHTS=""            # regression weights prefix, e.g. .../weights_hm3_no_hla/weights.
export FRQ=""                # allele frequency prefix, e.g. .../1000G.mac5eur.
export W_HM3_SNPLIST=""      # w_hm3.snplist for munge_sumstats.py --merge-alleles

# --- MAGMA reference files -----------------------------------------------------------
export GENE_LOC=""           # NCBI37.3.gene.loc
export REF=""                # g1000_eur plink prefix (.bed/.bim/.fam)

# --- locations -----------------------------------------------------------------------
export REPO=""               # this repository (the folder that holds genetics/ and hpc/)
export WORK=""               # working directory: lists, inputs, outputs and logs go here
