#!/usr/bin/env python3
"""
Score many gene modules on one or more raw-count h5ad files on a common scale,
streaming rows with h5py (no full load).

Score = scanpy score_genes recipe (Tirosh et al. 2016): mean log-normalised
expression of the module genes minus the mean of control genes drawn from
expression bins (ctrl_size 50, 25 bins), using scanpy's bin sampler. Bins are
cut on a balanced gene-mean profile, the average of per-source mean profiles
(--balance-col), so the largest source does not set them. Normalisation: CP10k
over the genes in the file, then log1p. The number of module genes detected
(count > 0) per cell is also written.

Uses scanpy's private _score_genes_bins (checked with scanpy 1.12).

Modules: csv with columns module, gene (category optional). Genes absent from
the object are dropped; modules with < --min-genes genes present are skipped.
All files must share the same var_names in the same order.

    python score_modules.py --h5ad fetal_subset.h5ad invitro.h5ad --modules modules.csv \\
        --balance-col source --out-dir module_scores/
"""
import argparse
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from scanpy.tools._score_genes import _score_genes_bins


def dec(a):
    return np.array([x.decode() if isinstance(x, bytes) else x for x in a], dtype=object)

def from_codes(cats, codes):
    # categorical code -1 means missing; plain indexing would return the last category
    codes = np.asarray(codes)
    out = np.asarray(cats, dtype=object)[np.where(codes < 0, 0, codes)]
    out[codes < 0] = None
    return out



def obs_col(obs, k):
    g = obs[k]
    if isinstance(g, h5py.Group):
        return from_codes(dec(g["categories"][:]), g["codes"][:])
    return dec(g[:])


def blocks(f, step):
    X = f["X"]
    indptr = X["indptr"][:]
    n, G = len(indptr) - 1, len(f["var"][f["var"].attrs["_index"]])
    for r0 in range(0, n, step):
        r1 = min(r0 + step, n)
        lo, hi = indptr[r0], indptr[r1]
        yield r0, r1, sparse.csr_matrix((X["data"][lo:hi], X["indices"][lo:hi], indptr[r0:r1 + 1] - lo),
                                        shape=(r1 - r0, G))


def lognorm(blk, target=1e4):
    tot = np.asarray(blk.sum(1)).ravel()
    tot[tot == 0] = 1
    b = blk.astype(np.float32)
    b.data = np.log1p(b.data / np.repeat(tot, np.diff(b.indptr)).astype(np.float32) * target)
    return b


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h5ad", nargs="+", required=True, type=Path, help="raw-count files (CSR X)")
    ap.add_argument("--modules", required=True, type=Path)
    ap.add_argument("--balance-col", default=None, help="obs column defining sources for the balanced profile")
    ap.add_argument("--min-genes", type=int, default=5)
    ap.add_argument("--ctrl-size", type=int, default=50)
    ap.add_argument("--n-bins", type=int, default=25)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--step", type=int, default=50_000)
    ap.add_argument("--out-dir", required=True, type=Path)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    with h5py.File(args.h5ad[0], "r") as f:
        genes = pd.Index(dec(f["var"][f["var"].attrs["_index"]][:]).astype(str))
    for p in args.h5ad[1:]:
        with h5py.File(p, "r") as f:
            if not pd.Index(dec(f["var"][f["var"].attrs["_index"]][:]).astype(str)).equals(genes):
                raise SystemExit(f"{p}: var_names differ from {args.h5ad[0]}")
    G = len(genes)

    mods = pd.read_csv(args.modules)
    mods = mods[mods.gene.isin(genes)]
    sizes = mods.groupby("module").gene.nunique()
    names = sorted(sizes[sizes >= args.min_genes].index)
    print(f"{len(names)} modules with >= {args.min_genes} genes present; skipped: {sorted(set(sizes.index) - set(names))}")

    # pass 1: per-source mean log-expression, integer check
    sums, ns, nonint = {}, {}, 0
    for p in args.h5ad:
        with h5py.File(p, "r") as f:
            src = obs_col(f["obs"], args.balance_col) if args.balance_col else np.full(f["X"]["indptr"].shape[0] - 1, p.stem, object)
            for r0, r1, blk in blocks(f, args.step):
                nonint += int((blk.data % 1 != 0).sum())
                L = lognorm(blk)
                s = src[r0:r1]
                for v in np.unique(s):
                    rows = np.flatnonzero(s == v)
                    sums[v] = sums.get(v, 0) + np.asarray(L[rows].sum(0)).ravel()
                    ns[v] = ns.get(v, 0) + len(rows)
    if nonint:
        raise SystemExit(f"{nonint:,} non-integer values: X is not raw counts")
    profiles = pd.DataFrame({v: sums[v] / ns[v] for v in sums}, index=genes)
    profiles["balanced"] = profiles.mean(1)
    profiles.to_csv(args.out_dir / "gene_mean_profiles.csv.gz")

    pool = genes.astype("string")
    means_row = profiles["balanced"].to_numpy()[None, :]
    W = np.zeros((G, len(names)))
    M = np.zeros((G, len(names)), np.float32)
    crow = []
    for j, m in enumerate(names):
        used = pd.Index(sorted(mods[mods.module == m].gene.unique()))
        np.random.seed(args.seed)
        ctrl = pd.Index([], dtype="string")
        for r in _score_genes_bins(used, pool, ctrl_as_ref=True, ctrl_size=args.ctrl_size, n_bins=args.n_bins,
                                   get_subset=lambda g: means_row):
            ctrl = ctrl.union(r)
        W[genes.get_indexer(used), j] += 1.0 / len(used)
        W[genes.get_indexer(ctrl), j] -= 1.0 / len(ctrl)
        M[genes.get_indexer(used), j] = 1
        crow.append({"module": m, "n_genes": len(used), "n_control_genes": len(ctrl), "control_genes": ";".join(ctrl)})
    pd.DataFrame(crow).to_csv(args.out_dir / "control_genes.csv", index=False)

    for p in args.h5ad:
        with h5py.File(p, "r") as f:
            cells = dec(f["obs"][f["obs"].attrs["_index"]][:])
            sc_ = np.zeros((len(cells), len(names)), np.float32)
            nd = np.zeros((len(cells), len(names)), np.uint16)
            for r0, r1, blk in blocks(f, args.step):
                sc_[r0:r1] = lognorm(blk) @ W
                nd[r0:r1] = (blk > 0).astype(np.float32) @ M
        out = pd.DataFrame({"cell": cells})
        for j, m in enumerate(names):
            out[f"score|{m}"] = sc_[:, j]
            out[f"ndet|{m}"] = nd[:, j]
        out.to_csv(args.out_dir / f"{p.stem}.module_scores.csv.gz", index=False)
        print(f"{p.name}: {len(cells):,} cells scored")


if __name__ == "__main__":
    main()
