#!/usr/bin/env python3
"""
Distance between protocols on a gene set, per stage bin, to test whether
protocols converge or diverge along differentiation.

Input: pseudobulk counts per replicate unit (build_pseudobulk.py output, e.g.
grouped by protocol x stage bin x sample x donor). Units with < --min-cells
cells are dropped; log2 CPM; each gene z-scored across all units. Distance
between two protocols in a bin = Euclidean distance between their unit means
over the gene set / sqrt(n genes). Reported per pair and as the mean over pairs.

Intervals: units resampled within protocol x bin. Null: random gene sets of the
same size, matched gene by gene on mean-expression decile; the change in
distance from the first to the last bin is compared with the null change.

    python protocol_distance.py --counts-npz pb/pseudobulk_counts.npz --groups-csv pb/pseudobulk_groups.csv \\
        --protocol-col protocol --bin-col bin --bins Early Mid Late \\
        --gene-set patterning=patterning.txt --gene-set maturation=maturation.txt --out-dir distances/
"""
import argparse
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--counts-npz", required=True, type=Path)
    ap.add_argument("--groups-csv", required=True, type=Path)
    ap.add_argument("--protocol-col", required=True)
    ap.add_argument("--bin-col", required=True)
    ap.add_argument("--bins", nargs="+", required=True, help="bin order; first and last define the change")
    ap.add_argument("--protocols", nargs="+", default=None)
    ap.add_argument("--gene-set", action="append", required=True, metavar="NAME=genes.txt")
    ap.add_argument("--min-cells", type=int, default=30)
    ap.add_argument("--n-boot", type=int, default=1000)
    ap.add_argument("--n-null", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out-dir", required=True, type=Path)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(args.seed)

    z = np.load(args.counts_npz, allow_pickle=True)
    counts, genes = z["counts"].astype(np.float64), pd.Index(np.asarray(z["genes"]).astype(str))
    U = pd.read_csv(args.groups_csv)
    keep = (U.n_cells >= args.min_cells).to_numpy() & U[args.bin_col].astype(str).isin(args.bins).to_numpy()
    U, counts = U[keep].reset_index(drop=True), counts[keep]
    lcpm = np.log2(counts / counts.sum(1, keepdims=True) * 1e6 + 1)
    sd = lcpm.std(0)
    Z = (lcpm - lcpm.mean(0)) / np.where(sd > 0, sd, 1)
    prot = args.protocols or sorted(U[args.protocol_col].astype(str).unique())
    pairs = list(combinations(prot, 2))
    grp = {(p, b): np.flatnonzero((U[args.protocol_col].astype(str) == p).to_numpy() &
                                  (U[args.bin_col].astype(str) == b).to_numpy()) for p in prot for b in args.bins}
    empty = [k for k, v in grp.items() if len(v) == 0]
    if empty:
        raise SystemExit(f"no units for {empty}")
    print(U.groupby([args.protocol_col, args.bin_col]).size().to_string())

    def dists(gidx, boot=False):
        cent = {k: Z[np.ix_(rng.choice(ii, len(ii)) if boot else ii, gidx)].mean(0) for k, ii in grp.items()}
        return {(b, p, q): np.linalg.norm(cent[(p, b)] - cent[(q, b)]) / np.sqrt(len(gidx))
                for b in args.bins for p, q in pairs}

    dec = pd.qcut(lcpm.mean(0), 10, labels=False, duplicates="drop")
    by_dec = {q: np.flatnonzero(dec == q) for q in np.unique(dec)}
    first, last = args.bins[0], args.bins[-1]

    def summarise(d, pair):
        if pair is None:
            return {b: np.mean([d[(b, p, q)] for p, q in pairs]) for b in args.bins}
        return {b: d[(b,) + pair] for b in args.bins}

    rows = []
    for spec in args.gene_set:
        name, path = spec.split("=", 1)
        gidx = genes.get_indexer([g for g in Path(path).read_text().split() if g in genes])
        obs = dists(gidx)
        boots = [dists(gidx, boot=True) for _ in range(args.n_boot)]
        nulls = [dists(np.array([rng.choice(by_dec[dec[g]]) for g in gidx])) for _ in range(args.n_null)]
        for pair in [None] + pairs:
            o = summarise(obs, pair)
            bt = pd.DataFrame([summarise(x, pair) for x in boots])
            nl = pd.DataFrame([summarise(x, pair) for x in nulls])
            chg, nchg = o[last] - o[first], nl[last] - nl[first]
            rows.append({"gene_set": name, "n_genes": len(gidx), "pair": "mean of pairs" if pair is None else "-".join(pair),
                         **{f"dist_{b}": o[b] for b in args.bins},
                         **{f"lo_{b}": bt[b].quantile(0.025) for b in args.bins},
                         **{f"hi_{b}": bt[b].quantile(0.975) for b in args.bins},
                         **{f"null_mean_{b}": nl[b].mean() for b in args.bins},
                         "change_last_minus_first": chg, "null_change_mean": nchg.mean(),
                         "p_change_lower_than_null": (np.sum(nchg <= chg) + 1) / (args.n_null + 1),
                         "p_change_higher_than_null": (np.sum(nchg >= chg) + 1) / (args.n_null + 1)})
    out = pd.DataFrame(rows)
    out.round(4).to_csv(args.out_dir / "protocol_distances.csv", index=False)
    print(out[out.pair == "mean of pairs"].round(3).T.to_string())


if __name__ == "__main__":
    main()
