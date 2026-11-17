# Composition

Cell-type proportion tests between two conditions, with the sample as the unit
of analysis and a cluster column (for example source, protocol or donor)
carrying the non-independence between samples. `composition_test.py`
(statsmodels) arcsine-sqrt transforms the proportions, fits OLS and a mixed
model with a random intercept per cluster, and gives a two-stage cluster
bootstrap CI (2,000 resamples) on the difference in mean proportion.
`propeller_test.R` runs `speckle::propeller` (arcsine-sqrt with limma
moderated t), unadjusted and with the cluster as a `duplicateCorrelation`
block. A cluster nested within condition can only enter as a random effect or
block; a fixed `~ condition + cluster` design is rank-deficient.

```bash
python composition_test.py --metadata cells.csv --sample-col sample_id \
    --cell-type-col cell_type --condition-col format --reference-level 3D \
    --cluster-col source --min-cells-per-sample 200 --out-dir composition/
Rscript propeller_test.R --input counts.csv --sample-col sample_id \
    --cell-type-col cell_type --condition-col format --reference-level 3D \
    --cluster-col source --out propeller_results.csv
```

`composition_test.py` takes a per-cell table (one row per cell; see
`utils/export_obs_columns.py`); `propeller_test.R` takes one row per sample x
cell type with an `n_cells` count column. Both conditions must be the only
levels present. The atlas analysis kept samples with at least 200 cells (the
script default is 0) and restricted the test to cell types present in both
conditions; apply that selection to the input. Without the cluster term,
proportion differences look more significant than the number of independent
sources supports.
