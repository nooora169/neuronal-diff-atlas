#!/bin/bash
# Binary gene-set annotation (make_annot.py) and LD scores (ldsc.py --l2) for one
# gene list, chromosomes 1-22. Run once per group and once for the background list.
#
#   LDSC_REPO=ldsc GENE_COORD=Gene2Pos_mod.ldscRef PLINK=1000G_EUR_Phase3_plink/1000G.EUR.QC. \
#   HM3=1000G_EUR_Phase3_plink/hm. bash annot_l2.sh markers/bin3.txt bin3 annots/
#
# Writes <out_dir>/<name>_<chr>.annot.gz and the matching .l2.ldscore.gz / .l2.M files.
# LDSC is Python 2: put its environment first on PATH before running.
set -euo pipefail
GENES=${1:?usage: annot_l2.sh <gene list> <name> <out dir>}
NAME=${2:?usage: annot_l2.sh <gene list> <name> <out dir>}
OUT=${3:?usage: annot_l2.sh <gene list> <name> <out dir>}
: "${LDSC_REPO:?set LDSC_REPO to a clone of github.com/bulik/ldsc}"
: "${GENE_COORD:?set GENE_COORD to a GRCh37 gene coordinate file (GENE CHR START END)}"
: "${PLINK:?set PLINK to the 1000G EUR plink prefix, e.g. .../1000G.EUR.QC.}"
: "${HM3:?set HM3 to the HapMap3 SNP list prefix, e.g. .../hm.}"
WINDOW=${WINDOW:-100000}
mkdir -p "$OUT"
for chr in $(seq 1 22); do
  [ -s "$OUT/${NAME}_${chr}.l2.ldscore.gz" ] && continue
  python "$LDSC_REPO/make_annot.py" --gene-set-file "$GENES" --gene-coord-file "$GENE_COORD" \
    --windowsize "$WINDOW" --bimfile "$PLINK$chr.bim" --annot-file "$OUT/${NAME}_${chr}.annot.gz"
  python "$LDSC_REPO/ldsc.py" --l2 --bfile "$PLINK$chr" --ld-wind-cm 1 \
    --annot "$OUT/${NAME}_${chr}.annot.gz" --thin-annot --out "$OUT/${NAME}_${chr}" \
    --print-snps "$HM3$chr.snp"
done
