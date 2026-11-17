# Fetal age mapping

Two estimators of where in vitro cells sit on a fetal reference age axis, with
leave-one-donor-out calibration and tests against culture day.
`pseudobulk_age_mapping.py` correlates (Pearson) log-CPM pseudobulk profiles
with one reference profile per fetal age and reports the best age and the
correlation-weighted mean of the 3 best ages. Genes are the top 2,000 by
variance across reference sample profiles, selected without in vitro data.
Intervals come from a bootstrap over genes and over sample units within each
display group. It takes the output of `../pseudobulk/build_pseudobulk.py`.
`cell_knn_age_mapping.py` gives each query cell the median age of its 20
nearest reference cells in a PCA fitted on the reference only, with a
two-stage bootstrap (samples, then cells) for group medians.
`mapping_tests.py` fits a mixed model of mapped age on culture day (random
intercept per dataset), permutes culture day across samples within dataset,
contrasts neurons with progenitors within sample and reports per-dataset
Spearman correlations.

```bash
python ../pseudobulk/build_pseudobulk.py --h5ad atlas.h5ad \
    --group-cols dataset sample label region cls age_days culture_day donor --out-dir pb/
python pseudobulk_age_mapping.py --counts-npz pb/pseudobulk_counts.npz --groups-csv pb/pseudobulk_groups.csv \
    --ref-query "dataset == 'fetal' and region == 'forebrain' and cls == 'NPC'" \
    --ref-age-col age_days --ref-donor-col donor --ref-sample-col sample \
    --query "label == 'cortical_NPC'" --unit-cols sample label \
    --display-cols dataset label culture_day --out-dir fam/cortical_NPC
python cell_knn_age_mapping.py --h5ad atlas_subset.h5ad --ref-query "..." --ref-age-col age_days \
    --ref-donor-col donor --query "..." --sample-col sample --display-cols dataset label culture_day \
    --genes fam/cortical_NPC/reference_genes.csv --out-dir fam_knn/cortical_NPC
python mapping_tests.py --table units.csv --age-col topk_age --day-col culture_day \
    --dataset-col dataset --sample-col sample --class-col cls --out-dir tests/
```

Use a reference matched in class and region to the query (for example
forebrain NPCs for cortical NPCs, midbrain neurons for dopaminergic neurons);
with a whole-brain reference, changes in composition across age are read as
age. The calibration error is in the units of the age column and sets the
smallest difference between groups worth interpreting. The resolution of any
estimate is also bounded by the spacing of ages in the reference grid
(`reference_grid.csv`).
