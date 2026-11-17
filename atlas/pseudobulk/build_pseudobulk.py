#!/usr/bin/env python3
"""
Sum raw counts in X per group (e.g. sample x cell type), reading the sparse
CSR matrix through h5py in chunks of cells, so memory does not grow with the
number of cells.

    python build_pseudobulk.py --h5ad atlas.h5ad --group-cols sample_id cell_type \\
        --out-dir pseudobulk/

Writes pseudobulk_counts.npz (raw sums, group x gene), pseudobulk_groups.csv
(group metadata and cell counts) and genes.csv. No normalisation is applied.
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import sparse


def read_obs_column(obs_grp, key):
    node = obs_grp[key]
    if isinstance(node, h5py.Group) and "categories" in node:
        cats = np.array([c.decode() if isinstance(c, bytes) else str(c) for c in node["categories"][:]], dtype=object)
        codes = node["codes"][:]
        out = np.full(codes.shape, "", dtype=object)
        ok = codes >= 0
        out[ok] = cats[codes[ok]]
        return out
    arr = node[:]
    if getattr(arr, "dtype", None) is not None and arr.dtype.kind in "SO":
        return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in arr], dtype=object)
    return np.array([str(x) for x in arr], dtype=object)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h5ad", required=True, type=Path, help="raw-count anndata")
    ap.add_argument("--group-cols", nargs="+", required=True, help="obs columns to concatenate into the group key")
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--chunk-size", type=int, default=100_000)
    args = ap.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)

    with h5py.File(args.h5ad, "r") as h:
        obs = h["obs"]
        cols = {c: read_obs_column(obs, c) for c in args.group_cols}
        n_cells = len(next(iter(cols.values())))
        group_key = pd.Series(["||".join(str(cols[c][i]) for c in args.group_cols) for i in range(n_cells)])

        groups = pd.Index(sorted(group_key.unique()))
        gidx = pd.Series(np.arange(len(groups)), index=groups)
        codes = gidx.reindex(group_key).to_numpy()
        n_groups = len(groups)
        print(f"{n_cells:,} cells -> {n_groups:,} groups ({'x'.join(args.group_cols)})")

        var = h["var"]
        vi = var.attrs.get("_index", "_index")
        genes = np.array([g.decode() if isinstance(g, bytes) else g for g in var[vi][:]], dtype=object)
        n_genes = len(genes)

        X = h["X"]
        if not (isinstance(X, h5py.Group) and {"data", "indices", "indptr"} <= set(X)):
            sys.exit("X is not a sparse CSR matrix")
        indptr = X["indptr"][:]
        assert len(indptr) - 1 == n_cells, f"cell count mismatch: {len(indptr)-1} vs {n_cells}"

        acc = np.zeros((n_groups, n_genes), dtype=np.float64)
        t0 = time.time()
        for s in range(0, n_cells, args.chunk_size):
            e = min(s + args.chunk_size, n_cells)
            lo, hi = indptr[s], indptr[e]
            sub = sparse.csr_matrix(
                (X["data"][lo:hi].astype(np.float64), X["indices"][lo:hi], indptr[s:e + 1] - lo),
                shape=(e - s, n_genes))
            c = codes[s:e]
            G = sparse.csr_matrix((np.ones(e - s), (c, np.arange(e - s))), shape=(n_groups, e - s))
            acc += (G @ sub).toarray()
            if (s // args.chunk_size) % 5 == 0:
                el = time.time() - t0
                print(f"  {e:,}/{n_cells:,} cells  {el:6.1f}s  eta {el*(n_cells-e)/max(e,1):6.1f}s", flush=True)

    n_cells_per_group = group_key.value_counts().reindex(groups).to_numpy()
    gdf = pd.DataFrame({"group": groups, "n_cells": n_cells_per_group, "total_counts": acc.sum(1)})
    gdf[args.group_cols] = gdf["group"].str.split("\\|\\|", expand=True)

    np.savez_compressed(args.out_dir / "pseudobulk_counts.npz", counts=acc.astype(np.float32),
                         groups=groups.to_numpy().astype(str), genes=genes.astype(str))
    gdf.to_csv(args.out_dir / "pseudobulk_groups.csv", index=False)
    pd.DataFrame({"gene": genes}).to_csv(args.out_dir / "genes.csv", index=False)
    print(f"\nwrote {args.out_dir}/ ({time.time()-t0:.1f}s total)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
