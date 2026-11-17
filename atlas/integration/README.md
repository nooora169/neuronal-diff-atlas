# Integration

Two integration methods with different roles. `scpoli_integration.py` trains
one scPoli model on the whole object (no reference/query split) and writes the
latent `X_scpoli`, which is the embedding used for clustering and UMAP. scPoli
has no corrected-expression output, so `scvi_scanvi_correction.py` runs
scVI/scANVI in reference-query mode (one batch as reference, the rest mapped
onto it) and writes a batch-corrected expression layer. Its scANVI query step
also predicts labels for the query cells, which are compared against the
held-out existing labels.

```bash
python scpoli_integration.py --h5ad atlas.h5ad --out-dir results/ \
    --condition-keys batch --cell-type-keys level_1 level_2 level_3
python scvi_scanvi_correction.py --in atlas.h5ad --out atlas_corrected.h5ad \
    --model-dir models/ --ref-batch fetal
```

scPoli settings used for the atlas: `condition_keys` = batch only,
`cell_type_keys` = the three hierarchy label levels, `unknown_ct_names=["nan"]`,
`embedding_dims=5`, 7 epochs with 5 pretraining epochs, `eta=10`,
`alpha_epoch_anneal=100`, condition key `batch`.
scVI/scANVI: `n_latent=30`, sample as an extra categorical covariate, and the
corrected layer on 2,000 seurat_v3 HVGs (the model itself trains on all genes in
`--in`). The corrected layer is a dense cells x genes float32 array, so size
memory accordingly. Both scripts need counts in `X`; scPoli needs `scarches`
and scVI needs `scvi-tools`.
