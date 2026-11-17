# Pseudotime

`compute_pseudotime.py` builds the shared pseudotime axis used for group
analyses (scDRS, LDSC bins): a batch-balanced subsample of a pre-integrated
object, diffusion pseudotime (DPT) on the integration embedding, and
equal-occupancy (quantile) bins. The root is the cell with the earliest
timepoint among the given progenitor cell types, or a cell named with
`--root-obs-name`. Lineage-specific trajectories with their own cells,
embedding and root rule are in `trajectory/`.

```bash
python compute_pseudotime.py --h5ad integrated.h5ad --out-dir pseudotime/ \
    --embedding-key X_scpoli --batch-col batch --time-col days_since_diff \
    --root-cell-types oRG vRG NPC IPCe tNPC dNPC --root-restrict dimensionality 2D 3D
```

Settings used for the atlas: 5,000 cells per batch across 8 batches (seed 42),
15 neighbours on `X_scpoli`, 15 diffusion components, DPT on 10, 20 bins, with
root candidates limited to in vitro (2D and 3D) cells.
