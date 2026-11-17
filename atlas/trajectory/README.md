# Trajectory

Gene-level trajectory fitting along one lineage filtered out of a larger
multi-lineage object, for questions where the shared axis in `pseudotime/` has
the wrong cells or embedding. `lineage_dpt.py` applies up to four filters
(writing the cell count after each), computes diffusion pseudotime from a root
chosen either as the cell with the highest count of a gene (`gene-argmax`,
TOP2A by default, with no cell-type constraint) or as the earliest progenitor
at the extreme of DC1 (`dc1-extreme`), and exports HVG counts and cell
metadata for tradeSeq. `fit_tradeseq.R` fits a GAM per gene along pseudotime
on a label-stratified subsample and runs `associationTest` and
`startVsEndTest`. `smooth_curves.R` refits the same GAM and exports
`predictSmooth` curves for the top genes by Wald statistic, a supplied marker
panel, and the top early and late genes by logFC.

```bash
python lineage_dpt.py --h5ad atlas.h5ad --embedding-key X_scANVI \
    --lineage-col cell_type --lineage-labels oRG NPC IPC ExN \
    --batch-col batch --include-batches batch1 batch2 \
    --exclude-cell-type-col cell_type --exclude-cell-types mNPC mExN \
    --root-gene TOP2A --out-dir lineage/
Rscript fit_tradeseq.R --counts lineage/tradeseq_counts.csv \
    --cellmeta lineage/tradeseq_cellmeta.csv --label-col cell_type --out-dir lineage/
Rscript smooth_curves.R --counts lineage/tradeseq_counts.csv \
    --cellmeta lineage/tradeseq_cellmeta.csv --label-col cell_type \
    --markers-file canonical_markers.txt --out-dir lineage/
```

`startVsEndTest` logFC is end minus start (negative means higher at the start
of the trajectory). This was checked on the atlas fit by comparing logFC with
the Spearman correlation of expression and pseudotime for rising and falling
markers; repeat the check on a new fit. A `gene-argmax` root depends on a
single cell's counts; the script warns when the maximum is tied.

Choose the embedding with `--lineage-order`, which writes the Spearman
correlation of each diffusion component and of pseudotime with the expected
label order and with culture day. For the 2D dopaminergic lineage (P_FPP ->
FPP -> NB -> DA, labels from `annotation/transfer_published_labels.py`) the
atlas used `X_pca`, `--root-rule dc1-extreme`, 50 neighbours and 15 PCs; the
scPoli latent separated DA from the progenitor states but ordered cells by
culture day. The cortical lineage used `X_scANVI`, 50 neighbours, 10 PCs and
the TOP2A root, with 3,000 HVGs and `nknots = 6`. Figure layout code is not
included.
