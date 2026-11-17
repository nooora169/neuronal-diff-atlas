#!/usr/bin/env python3
"""
Cut an scDRS scoring object out of a large raw-count h5ad.

Input: a cell table (csv/csv.gz) with an id column matching an obs column (or
obs_names) of the h5ad, plus the label columns to group on later. Output:
  <out>.h5ad   selected cells, X = raw integer counts (float32), labels in obs,
               plus a kNN graph in obsp (perform-downstream's heterogeneity test needs one)
  <out>.cov    const + log1p(n_genes), the scDRS covariate convention
  <out>.json   manifest (counts, label sizes, versions)

The h5ad is read backed and in chunks, so memory is the subset, not the full
object. HVGs for the graph are picked on a random subsample, and the
normalised matrix is built for those genes only; X itself is not changed.
Stops on non-integer counts.

    python build_scoring_object.py --h5ad atlas.h5ad --cells cells.csv.gz \\
        --id-col atlas_cell_id --labels celltype,pt_bin,dataset --out inputs/scdrs_cortex2d
"""
import argparse
import json
import sys
import time
from importlib.metadata import version
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h5ad", required=True, type=Path, help="raw-count source object")
    ap.add_argument("--cells", required=True, type=Path, help="cell table: id column + label columns")
    ap.add_argument("--id-col", required=True, help="id column in --cells")
    ap.add_argument("--obs-id-col", default=None, help="matching obs column in the h5ad (default: obs_names)")
    ap.add_argument("--labels", required=True, help="comma-separated label columns of --cells to keep")
    ap.add_argument("--out", required=True, type=Path, help="output prefix")
    ap.add_argument("--max-missing", type=int, default=0, help="cells allowed to be absent from the h5ad")
    ap.add_argument("--chunk", type=int, default=100_000)
    ap.add_argument("--n-hvg", type=int, default=2000)
    ap.add_argument("--hvg-subsample", type=int, default=200_000)
    ap.add_argument("--n-neighbors", type=int, default=15)
    ap.add_argument("--n-pcs", type=int, default=20)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    t0 = time.time()
    log = lambda m: print(f"[{time.time() - t0:7.0f} s] {m}", flush=True)
    labels = args.labels.split(",")

    cells = pd.read_csv(args.cells, dtype={args.id_col: str}).set_index(args.id_col)
    a = ad.read_h5ad(args.h5ad, backed="r")
    ids = (a.obs[args.obs_id_col] if args.obs_id_col else a.obs_names.to_series()).astype(str).to_numpy()
    if len(set(ids)) != len(ids):
        sys.exit("cell ids are not unique in the h5ad")
    pos_of = pd.Series(np.arange(len(ids)), index=ids)
    miss = ~cells.index.isin(pos_of.index)
    log(f"{a.n_obs:,} x {a.n_vars:,} in h5ad; {len(cells):,} requested; {int(miss.sum())} missing")
    if miss.sum() > args.max_missing:
        sys.exit(f"{int(miss.sum()):,} cells not found (first: {cells.index[miss][:5].tolist()})")
    missing_ids = cells.index[miss].tolist()
    cells = cells[~miss]
    pos = pos_of.loc[cells.index].to_numpy()
    order = np.argsort(pos)
    pos, cells = pos[order], cells.iloc[order]

    parts, nonint = [], 0
    for i in range(0, len(pos), args.chunk):
        x = a.X[pos[i:i + args.chunk]]
        x = x.tocsr() if sp.issparse(x) else sp.csr_matrix(x)
        nonint += int(np.count_nonzero(np.mod(x.data, 1)))
        parts.append(x.astype(np.float32))
        log(f"read {min(i + args.chunk, len(pos)):,}/{len(pos):,}")
    if nonint:
        sys.exit(f"{nonint:,} non-integer values: X is not raw counts")
    X = sp.vstack(parts, format="csr")
    del parts

    obs = cells[labels].copy()
    for c in labels:
        obs[c] = obs[c].astype(str).astype("category")
    obs["n_genes"] = np.diff(X.indptr)
    obs["total_counts"] = np.asarray(X.sum(1)).ravel()
    if (obs.n_genes == 0).any():
        sys.exit(f"{int((obs.n_genes == 0).sum())} cells have no counts")
    sub = ad.AnnData(X=X, obs=obs, var=a.var.copy())

    rng = np.random.default_rng(args.seed)
    k = min(args.hvg_subsample, sub.n_obs)
    s = sub[np.sort(rng.choice(sub.n_obs, k, replace=False))].copy()
    sc.pp.normalize_total(s, target_sum=1e4)
    sc.pp.log1p(s)
    sc.pp.highly_variable_genes(s, n_top_genes=args.n_hvg)
    hvg = s.var_names[s.var.highly_variable.to_numpy()]
    del s
    g = sub[:, hvg].copy()
    g.X = g.X.multiply(1e4 / obs.total_counts.to_numpy()[:, None]).tocsr().astype(np.float32)
    g.X.data = np.log1p(g.X.data)
    sc.pp.pca(g, n_comps=max(40, args.n_pcs), random_state=args.seed)
    sc.pp.neighbors(g, n_neighbors=args.n_neighbors, n_pcs=args.n_pcs, random_state=args.seed)
    sub.obsm["X_pca"] = g.obsm["X_pca"]
    sub.obsp["connectivities"], sub.obsp["distances"] = g.obsp["connectivities"], g.obsp["distances"]
    sub.uns["neighbors"] = g.uns["neighbors"]
    del g
    log("kNN graph done")

    args.out.parent.mkdir(parents=True, exist_ok=True)
    sub.write_h5ad(f"{args.out}.h5ad")
    pd.DataFrame({"const": 1.0, "log1p_n_genes": np.log1p(obs.n_genes.astype(float))},
                 index=obs.index).to_csv(f"{args.out}.cov", sep="\t")
    man = {"source": args.h5ad.name, "seed": args.seed, "n_cells": int(sub.n_obs), "n_genes": int(sub.n_vars),
           "missing": missing_ids, "median_n_genes": float(obs.n_genes.median()),
           "median_total_counts": float(obs.total_counts.median()), "n_hvg_subsample": k,
           "versions": {m: version(m) for m in ("scanpy", "anndata", "numpy", "pandas")},
           **{f"n_{c}": obs[c].value_counts().to_dict() for c in labels if obs[c].nunique() <= 60}}
    Path(f"{args.out}.json").write_text(json.dumps(man, indent=2, default=str))
    log(f"wrote {args.out}.h5ad / .cov / .json")


if __name__ == "__main__":
    main()
