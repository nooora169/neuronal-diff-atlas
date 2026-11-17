# Pseudobulk

`build_pseudobulk.py` sums raw counts in `X` per group (for example sample x
cell type), reading the sparse matrix through `h5py` in chunks of cells, so it
runs on objects too large to load with scanpy. Normalisation is left to the
downstream step. `fidelity_equivalence_test.py` takes that output and asks
whether one condition resembles a reference profile (for example fetal) more
than another: each sample's log1p CPM profile is correlated with the reference
(Pearson and Spearman), and the two conditions are compared with a two-stage
cluster bootstrap of the difference in medians (2,000 resamples), a mixed model
with a random intercept per cluster, a TOST equivalence test and the minimum
detectable difference (80% power, two-sided alpha 0.05). TOST and the minimum
detectable difference use cluster-level means. Mapping of in vitro samples to
fetal age is in `fetal_age_mapping/`.

```bash
python build_pseudobulk.py --h5ad atlas.h5ad --group-cols sample_id cell_type \
    --out-dir pseudobulk/
python fidelity_equivalence_test.py --counts-npz pseudobulk/pseudobulk_counts.npz \
    --groups-csv pseudobulk/pseudobulk_groups.csv --sample-col sample_id \
    --condition-col format --reference-condition fetal \
    --test-conditions 2D 3D --cluster-col source --margin 0.0196 \
    --min-cells-per-sample 50 --adjust-cols fate --adjust-numeric-cols day \
    --out-dir fidelity/
```

The equivalence margin must be fixed before the test; the script does not
choose one. The atlas used 10% of the dynamic range of the metric, taken as the
difference in median correlation between two positive-control contrasts, and
required at least 50 cells per sample (the script default is 0).
`--adjust-cols` and `--adjust-numeric-cols` add per-sample covariates such as
differentiation fate and culture day to a second mixed model, for cases where
conditions differ in those across datasets. With few independent clusters per
condition the minimum detectable difference is large, and a non-significant
difference does not show equivalence.
