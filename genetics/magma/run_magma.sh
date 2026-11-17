#!/bin/bash
# MAGMA gene analysis for one trait, with the SNP -> gene annotation built on
# matching genome builds: 1000G EUR (GRCh37) SNPs on NCBI37.3 gene locations,
# +-10 kb window (the scDRS release convention). Mixing a GRCh37 .bim with a
# GRCh38 gene.loc silently mis-assigns SNPs wherever coordinates moved.
#
# Reference files (https://cncr.nl/research/magma/): magma binary (v1.10),
# NCBI37.3.gene.loc, g1000_eur.{bed,bim,fam}.
#
#   MAGMA=magma GENE_LOC=NCBI37.3.gene.loc REF=g1000_eur \
#     bash run_magma.sh scz.pval.txt out/scz
#
# Large GWAS (e.g. height) can take many hours as one job. Set CHR=1..22 to run a
# single chromosome (MAGMA --batch), then MERGE=1 with the same OUT prefix to
# combine the 22 parts into OUT.genes.out. When the 22 jobs run in parallel,
# let one finish the annotation first so they do not all build it at once.
set -euo pipefail

PVAL=${1:?usage: run_magma.sh <pval file (SNP P N)> <out prefix>}
OUT=${2:?usage: run_magma.sh <pval file (SNP P N)> <out prefix>}
MAGMA=${MAGMA:-magma}
: "${GENE_LOC:?set GENE_LOC to NCBI37.3.gene.loc}"
: "${REF:?set REF to the g1000_eur PLINK prefix}"
WINDOW=${WINDOW:-10,10}
ANNOT_PREFIX=${ANNOT_PREFIX:-$(dirname "$OUT")/annot_$(basename "$REF")_$(basename "$GENE_LOC" .gene.loc)_w${WINDOW/,/_}}
mkdir -p "$(dirname "$OUT")"

# build check: rs3131972 sits at 752721 in GRCh37 and 817341 in GRCh38
pos=$(awk '$2=="rs3131972"{print $4; exit}' "$REF.bim")
if [ -n "$pos" ] && [ "$pos" != 752721 ]; then
  echo "warning: $REF.bim does not look like GRCh37 (rs3131972 at $pos)" >&2
fi
case "$(basename "$GENE_LOC")" in
  *38*) echo "warning: $GENE_LOC looks like a GRCh38 gene.loc; the 1000G .bim is GRCh37" >&2 ;;
esac

if [ "${MERGE:-0}" = 1 ]; then
  n=$( (ls "$OUT".batch*_chr.genes.out 2>/dev/null || true) | wc -l)
  [ "$n" -eq 22 ] || { echo "only $n of 22 chromosome outputs for $OUT" >&2; exit 1; }
  "$MAGMA" --merge "$OUT" --out "$OUT"
  exit 0
fi

if [ ! -s "$ANNOT_PREFIX.genes.annot" ]; then
  "$MAGMA" --annotate window="$WINDOW" --snp-loc "$REF.bim" --gene-loc "$GENE_LOC" --out "$ANNOT_PREFIX"
fi

BATCH=()
[ -n "${CHR:-}" ] && BATCH=(--batch "$CHR" chr)
"$MAGMA" ${BATCH[@]+"${BATCH[@]}"} --bfile "$REF" --pval "$PVAL" ncol=N \
  --gene-annot "$ANNOT_PREFIX.genes.annot" --out "$OUT"
