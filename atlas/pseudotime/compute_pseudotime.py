#!/usr/bin/env python3
"""
Batch-balanced subsample, diffusion pseudotime (DPT) on a pre-integrated
embedding (e.g. X_scpoli), and equal-occupancy pseudotime bins. The root is the
cell with the earliest --time-col value among --root-cell-types, or the cell
named by --root-obs-name.

    python compute_pseudotime.py --h5ad integrated.h5ad --out-dir pseudotime/ \\
        --embedding-key X_scpoli --batch-col batch --time-col days_since_diff \\
        --root-cell-types NPC oRG vRG
"""
from __future__ import annotations

import argparse
import random
import sys
from pathlib import Path


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h5ad", required=True, type=Path)
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--embedding-key", default="X_scpoli")
    ap.add_argument("--batch-col", default="batch")
    ap.add_argument("--cell-type-col", default="cell_type")
    ap.add_argument("--time-col", default=None,
                     help="numeric timepoint column, used to pick the earliest progenitor as DPT root")
    ap.add_argument("--root-cell-types", nargs="+", default=[],
                     help="candidate cell types for the DPT root (earliest --time-col value wins)")
    ap.add_argument("--root-obs-name", default=None, help="pick this exact cell as root instead")
    ap.add_argument("--root-restrict", nargs="+", default=None, metavar=("COL", "VALUE"),
                     help="only cells with obs COL in VALUE... can be the root, e.g. dimensionality 2D 3D")
    ap.add_argument("--n-per-batch", type=int, default=5000)
    ap.add_argument("--n-bins", type=int, default=20)
    ap.add_argument("--n-neighbors", type=int, default=15)
    ap.add_argument("--n-dcs", type=int, default=10)
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    import numpy as np
    import pandas as pd
    import anndata as ad
    import scanpy as sc

    random.seed(args.seed)
    np.random.seed(args.seed)
    args.out_dir.mkdir(parents=True, exist_ok=True)

    adata_full = ad.read_h5ad(args.h5ad, backed="r")
    obs = adata_full.obs.copy()
    if args.embedding_key not in adata_full.obsm:
        sys.exit(f"obsm has no {args.embedding_key!r}. Available: {list(adata_full.obsm.keys())}")

    idx_keep = []
    for batch, grp in obs.groupby(args.batch_col, observed=True):
        n = min(len(grp), args.n_per_batch)
        idx_keep.extend(grp.sample(n, random_state=args.seed).index.tolist())
        print(f"  {batch}: {n:,}")
    idx_keep = sorted(idx_keep)
    print(f"subset: {len(idx_keep):,} cells")

    pos = obs.index.get_indexer(idx_keep)
    sub = adata_full[pos].to_memory()
    sub.obs_names_make_unique()

    sc.pp.neighbors(sub, use_rep=args.embedding_key, n_neighbors=args.n_neighbors, random_state=args.seed)
    sc.tl.diffmap(sub, n_comps=args.n_dcs + 5, random_state=args.seed)

    if args.root_obs_name:
        root_cell = args.root_obs_name
    else:
        sub_obs = sub.obs.copy()
        candidate_mask = pd.Series(True, index=sub_obs.index)
        if args.root_cell_types:
            candidate_mask &= sub_obs[args.cell_type_col].isin(args.root_cell_types)
        if args.root_restrict:
            col, *vals = args.root_restrict
            candidate_mask &= sub_obs[col].astype(str).isin(vals)
        candidates = sub_obs[candidate_mask]
        if args.time_col:
            t = pd.to_numeric(candidates[args.time_col], errors="coerce")
            candidates = candidates.loc[t.notna()]
            root_cell = t.loc[candidates.index].idxmin() if len(candidates) else sub_obs.index[0]
        else:
            root_cell = candidates.index[0] if len(candidates) else sub_obs.index[0]
    root_idx = sub.obs_names.get_loc(root_cell)
    print(f"root cell: {root_cell}")

    sub.uns["iroot"] = root_idx
    sc.tl.dpt(sub, n_dcs=args.n_dcs)

    valid = ~sub.obs["dpt_pseudotime"].isna()
    bins = pd.qcut(sub.obs.loc[valid, "dpt_pseudotime"], q=args.n_bins,
                    labels=[f"pt_bin_{i:02d}" for i in range(args.n_bins)])
    sub.obs["pseudotime_bin"] = pd.Categorical(np.where(valid, bins.astype(str), "unassigned"))

    print("\npseudotime bin sizes:")
    print(sub.obs["pseudotime_bin"].value_counts().sort_index().to_string())

    sc.tl.umap(sub, random_state=args.seed)

    out_h5ad = args.out_dir / "pseudotime_subset.h5ad"
    sub.write_h5ad(out_h5ad)
    sub.obs[[args.batch_col, args.cell_type_col, "dpt_pseudotime", "pseudotime_bin"]].to_csv(
        args.out_dir / "pseudotime_bins.tsv", sep="\t")
    print(f"\nwrote {out_h5ad}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
