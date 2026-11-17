#!/bin/bash
# Smoke test on synthetic data: checks that the genetics scripts run end to end
# and that scDRS scoring is deterministic. LDSC is replaced by stub_ldsc/, which
# only records the commands it would run. Takes a few minutes.
#   bash tests/smoke/run_smoke.sh [python]   (needs scdrs on PATH)
set -euo pipefail
PY=${1:-python}
HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(cd "$HERE/../.." && pwd)
G=${GENETICS_DIR:-$REPO/genetics}
W=$(mktemp -d)
trap 'rm -rf "$W"' EXIT
cd "$W"
step() { echo; echo "== $*"; }

step synthetic data
"$PY" "$HERE/make_synthetic.py" --out-dir data

step magma gene sets
"$PY" "$G/magma/build_gene_sets.py" --genes-out data/*.genes.out --gene-loc data/genes.gene.loc \
  --out-prefix gs/magma --n-max 200 >/dev/null
"$PY" "$G/magma/gene_set_variants.py" --zscores gs/magma.zscore.tsv --gene-loc data/genes.gene.loc \
  --sizes 100 --n-max 200 --out-dir gs/variants >/dev/null
ls gs gs/variants

step scdrs
"$PY" "$G/scdrs/build_scoring_object.py" --h5ad data/counts.h5ad --cells data/cells.csv.gz --id-col cell_id \
  --labels celltype,batch --out inputs/obj
for run in 1 2; do
  "$PY" "$G/scdrs/score_matched_controls.py" --h5ad inputs/obj.h5ad --cov inputs/obj.cov \
    --gs gs/magma_top200.gs --gene-loc data/genes.gene.loc --mode fine --batch-col batch \
    --groups celltype --n-ctrl 50 --out-dir out/run$run 2>&1 | grep '^\['
done
for f in out/run1/*.score.gz; do  # compare content: the gzip header carries a timestamp
  cmp -s <(gzip -dc "$f") <(gzip -dc "out/run2/$(basename "$f")") || { echo "not deterministic: $f"; exit 1; }
done
for f in out/run1/*.scdrs_group.*; do
  cmp -s "$f" "out/run2/$(basename "$f")" || { echo "not deterministic: $f"; exit 1; }
done
echo "two runs identical"
"$PY" "$G/scdrs/group_tables.py" --group-dir out/run1 --by celltype --out tables/celltype.csv
"$PY" "$G/scdrs/diagnostics.py" --score-dir out/run1 --cells data/cells.csv.gz --id-col cell_id \
  --group-col celltype --batch-col batch --gs gs/magma_top200.gs --gene-loc data/genes.gene.loc \
  --h5ad inputs/obj.h5ad --out-dir diag >/dev/null

step ldsc
export LDSC_REPO=$HERE/stub_ldsc GENE_COORD=coord PLINK=ref/plink. HM3=ref/hm. BASELINE=base. WEIGHTS=w. FRQ=frq.
mkdir -p markers
printf "GENE1\nGENE2\n" > markers/bin1.txt; printf "GENE3\n" > markers/bin2.txt; printf "GENE1\nGENE2\nGENE3\n" > markers/markers.txt
for f in markers/*.txt; do bash "$G/ldsc/annot_l2.sh" "$f" "$(basename "$f" .txt)" annots >/dev/null; done
bash "$G/ldsc/make_ldcts.sh" annots markers > bins.ldcts
cat bins.ldcts
bash "$G/ldsc/h2cts.sh" data/traitA.sumstats.gz bins.ldcts results/traitA
"$PY" "$G/ldsc/sumstats_qc.py" --sumstats data/traitA.sumstats.gz data/traitB.sumstats.gz \
  --min-snps 100000 --out qc.tsv >/dev/null

echo; echo "smoke test passed"
