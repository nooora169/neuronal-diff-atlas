# scDRS

Per-cell GWAS disease scores with [scDRS](https://github.com/martinjzhang/scDRS)
(Zhang et al. 2022, v1.0.2) and group-level association, with control genes
matched on gene length.

## Steps

1. Gene sets come from `../magma/` (MAGMA on NCBI37.3 gene locations, ±10 kb
   window, top 1,000 genes per trait, weight = z).
2. `build_scoring_object.py` takes the cells to score out of a raw-count h5ad,
   stops if the counts are not integers, adds a kNN graph and writes the
   `const + log1p(n_genes)` covariate file.
3. `score_matched_controls.py --mode fine` scores every trait and runs the
   group analysis in the same process.
4. `group_tables.py` collects one long table per grouping. P comes from
   `assoc_mcz`, with BH within trait. It can also give the Spearman
   correlation with LDSC across groups.
5. `diagnostics.py` checks whether the signal is shared across traits (batch,
   gene length, a negative-control trait).

```bash
python build_scoring_object.py --h5ad atlas.h5ad --cells cells.csv.gz --id-col cell_id \
    --labels celltype,pt_bin,dataset --out inputs/cortex2d
python score_matched_controls.py --h5ad inputs/cortex2d.h5ad --cov inputs/cortex2d.cov \
    --gs magma10kb_top1000.gs --gene-loc NCBI37.3.gene.loc --mode fine --batch-col dataset \
    --groups celltype,pt_bin --out-dir out/fine/cortex2d
python group_tables.py --group-dir out/fine/cortex2d --by pt_bin --out tables/ptbin.csv
```

Each trait writes `<trait>.score.gz` (per-cell scores) and one
`<trait>.scdrs_group.<column>` per grouping. Each run also writes
`manifest_<mode>_<traits>.json` with the arguments, covariates, number of
strata and run time.

## Why match on gene length

MAGMA top-1,000 gene sets are enriched for long genes, and scDRS matches
control genes on mean and variance only. Datasets differ in how well they
capture long genes, so uncorrected scores can follow the dataset mix of a
group. In our data a negative-control trait (height) then showed the same
pattern as the disease traits. Gene-length quartiles were too coarse to remove
this, because many trait genes are longer than 500 kb. Six log-length bins
(<20, 20-50, 50-100, 100-250, 250-500, >500 kb) with a batch covariate did.

`--mode fine_cov` adds a per-cell long-gene covariate. It also removes real
long-gene expression in neurons, so we used it only as a sensitivity analysis.

For the batch covariate, use a technical batch such as dataset or 10x
chemistry. Do not use a column nested with what you test (for example sample,
when each sample is a single day or region). Use `--batch-col none` for
single-batch panels.

## Sensitivity analyses

We ran four variants next to the main analysis, for a few traits including
height as a negative control. A variant was only taken as support if height
stayed null in the same groups.

- Gene-set size: top 500 and top 2,000 genes instead of 1,000
  (`../magma/gene_set_variants.py`).
- No long-range LD regions: the MHC (chr6:25-34 Mb) and the 17q21.31 inversion
  (chr17:43.4-44.9 Mb, GRCh37) removed before taking the top 1,000, since one
  association in either region lifts many genes.
- Lineage only: score only the cells on one trajectory (`--keep-file`).
- A pre-specified pooled group, e.g. the late pseudotime bins of one lineage,
  added as an extra group column with `--obs-file`.

`diagnostics.py` is a general version of the checks we used to find the
gene-length effect; it does not reproduce the exact numbers of the
atlas-specific analysis.

## Environment and compute

- scDRS 1.0.2 group analysis fails on NumPy >= 2 (`np.float_`, and a float
  index from `rankdata`). Run `bash patch_scdrs_numpy2.sh <python>` once after
  installing.
- Scoring all traits in one call reuses the preprocessing; for large objects,
  run one trait per job (`--traits`) so a failed trait can be rerun alone.
- Run times and memory for the atlas panels are in `../../hpc/compute_resources.tsv`.
