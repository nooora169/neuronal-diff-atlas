# Gene scoring

`score_gene_set.py` scores every cell for one curated gene list with
`scanpy.tl.score_genes` (Tirosh method) on a raw-count object, and summarises
the score by obs columns. It is meant for curated panels such as a disease-gene
list; GWAS-derived gene sets go through `../../genetics/scdrs/`.

```bash
python score_gene_set.py --h5ad pseudotime_subset.h5ad --genes panel.txt \
    --score-name DD_score --group-cols cell_type region --out-dir dd_score/
```

For several literature-curated modules scored on a fetal reference and on in
vitro cells on one scale, `score_modules.py` streams every module in a
`module,gene` CSV across one or more raw-count files, with control-gene bins cut
on a balanced mean profile across sources (`--balance-col`) so the largest
source does not set them. `validate_modules.py` checks each module on labelled
reference cells: the expected group must have the highest mean and reach AUROC
>= 0.70, and the positivity threshold is the 95th percentile of the score in
negative reference cells. `summarize_modules.py` reports per group (for example
protocol x pseudotime bin) the mean score, SEM, fraction of cells with at least
2 module genes detected, and the percentage above the reference threshold.

```bash
python score_modules.py --h5ad fetal_subset.h5ad invitro.h5ad --modules modules.csv \
    --balance-col source --out-dir scores/
python validate_modules.py --scores scores/fetal_subset.module_scores.csv.gz \
    --labels fetal_obs.csv --tests tests.csv --out-dir validation/
python summarize_modules.py --scores scores/invitro.module_scores.csv.gz --labels invitro_obs.csv \
    --group-cols protocol bin --thresholds validation/module_validation.csv --out by_bin.csv
```

All files given to `score_modules.py` must have raw counts in a CSR `X` and the
same `var_names` in the same order. Keep region and stage modules disjoint, and
use a region label only where the dissection agrees with it, to limit label
noise in the reference groups. A Fisher fold-enrichment of high-scoring cells
per cell type is not included.
