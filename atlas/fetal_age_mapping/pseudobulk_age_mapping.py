#!/usr/bin/env python3
"""
Map in vitro pseudobulk profiles onto a fetal reference age axis by correlation.

Reference: one log-CPM profile per fetal age (pooled counts of the reference
rows at that age; ages with < --min-ref-cells cells dropped). Genes: the top
--n-genes by variance across reference sample profiles (no in vitro data
used), or all genes with --n-genes 0. Each query profile is correlated
(Pearson, log-CPM) with every age; estimates are the best age (argmax) and the
correlation-weighted mean of the --top-k best ages; delta_r = best - second best.

Units
  sample unit   rows sharing --unit-cols (e.g. sample x class), >= --min-cells cells
  display unit  rows sharing --display-cols (e.g. dataset x class x culture day), pooled

Intervals for display units: bootstrap (genes resampled, and sample units
resampled within the display unit). Calibration is leave-one-donor-out: the
reference and gene selection are rebuilt without a donor and that donor's
pooled profile is mapped (donors with more than one age are skipped).

Input is build_pseudobulk.py output (pseudobulk_counts.npz + pseudobulk_groups.csv),
with fetal and in vitro rows in the same files. Queries use pandas query syntax
on the groups table.

    python pseudobulk_age_mapping.py --counts-npz pb/pseudobulk_counts.npz --groups-csv pb/pseudobulk_groups.csv \\
        --ref-query "dataset == 'fetal' and region == 'forebrain' and cls == 'NPC'" \\
        --ref-age-col age_days --ref-donor-col donor --ref-sample-col sample \\
        --query "label == 'cortical_NPC'" --unit-cols sample label \\
        --display-cols dataset label culture_day --out-dir fam/cortical_NPC
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def logcpm(m):
    m = np.atleast_2d(m)
    t = m.sum(1, keepdims=True)
    t[t == 0] = 1
    return np.log1p(m / t * 1e6)


def corr(A, B):
    A = A - A.mean(1, keepdims=True)
    B = B - B.mean(1, keepdims=True)
    return (A @ B.T) / (np.linalg.norm(A, axis=1)[:, None] * np.linalg.norm(B, axis=1)[None, :])


def estimates(R, ages, k):
    o = np.argsort(-R, axis=1)
    top = o[:, :k]
    w = np.take_along_axis(R, top, 1)
    topk = (w * ages[top]).sum(1) / w.sum(1)
    rs = np.take_along_axis(R, o[:, :2], 1)
    return ages[o[:, 0]], topk, rs[:, 0], rs[:, 0] - rs[:, 1]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--counts-npz", required=True, type=Path)
    ap.add_argument("--groups-csv", required=True, type=Path)
    ap.add_argument("--ref-query", required=True)
    ap.add_argument("--ref-age-col", required=True, help="numeric age, e.g. days post conception")
    ap.add_argument("--ref-donor-col", required=True)
    ap.add_argument("--ref-sample-col", required=True)
    ap.add_argument("--query", required=True)
    ap.add_argument("--unit-cols", nargs="+", required=True)
    ap.add_argument("--display-cols", nargs="+", required=True)
    ap.add_argument("--n-genes", type=int, default=2000, help="0 = all genes")
    ap.add_argument("--top-k", type=int, default=3)
    ap.add_argument("--min-cells", type=int, default=50)
    ap.add_argument("--min-ref-cells", type=int, default=200)
    ap.add_argument("--n-boot", type=int, default=500)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out-dir", required=True, type=Path)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(args.seed)

    z = np.load(args.counts_npz, allow_pickle=True)
    counts, genes = z["counts"].astype(np.float64), np.asarray(z["genes"]).astype(str)
    G = pd.read_csv(args.groups_csv)
    if len(G) != len(counts):
        raise SystemExit("groups-csv and counts-npz have different row counts")
    F = G.query(args.ref_query).copy()
    F[args.ref_age_col] = pd.to_numeric(F[args.ref_age_col])
    Q = G.query(args.query).copy()

    def build_ref(exclude_donor=None):
        s = F if exclude_donor is None else F[F[args.ref_donor_col] != exclude_donor]
        nc = s.groupby(args.ref_age_col).n_cells.sum()
        ages = np.array(sorted(nc[nc >= args.min_ref_cells].index), float)
        prof = logcpm(np.vstack([counts[s.index[s[args.ref_age_col] == a]].sum(0) for a in ages]))
        sn = s.groupby(args.ref_sample_col).n_cells.sum()
        sids = sn[sn >= args.min_cells].index
        sprof = logcpm(np.vstack([counts[s.index[s[args.ref_sample_col] == x]].sum(0) for x in sids]))
        n = args.n_genes if 0 < args.n_genes < len(genes) else len(genes)
        g = np.sort(np.argsort(-sprof.var(0))[:n])
        return ages, prof, g, nc.reindex(ages).to_numpy()

    ages, prof, gsel, ncell = build_ref()
    pd.DataFrame({"age": ages, "n_cells": ncell}).to_csv(args.out_dir / "reference_grid.csv", index=False)
    pd.Series(genes[gsel], name="gene").to_csv(args.out_dir / "reference_genes.csv", index=False)
    print(f"reference: {len(ages)} ages ({ages.min():g}-{ages.max():g}), {len(gsel)} genes")

    def key(df, cols):
        return df[cols].astype(str).agg("|".join, axis=1)

    Q["unit"] = key(Q, args.unit_cols)
    Q["display"] = key(Q, args.display_cols)
    U = Q.groupby("unit").agg(n_cells=("n_cells", "sum"), display=("display", "first"))
    U = U[U.n_cells >= args.min_cells]
    ucounts = np.vstack([counts[Q.index[Q.unit == u]].sum(0) for u in U.index])
    D = Q.groupby("display").agg(n_cells=("n_cells", "sum"), n_units=("unit", "nunique"))
    D = D[D.n_cells >= args.min_cells]
    dcounts = np.vstack([counts[Q.index[Q.display == d]].sum(0) for d in D.index])

    def map_profiles(C):
        R = corr(logcpm(C)[:, gsel], prof[:, gsel])
        return R, estimates(R, ages, args.top_k)

    _, (am, tk, rmax, dr) = map_profiles(ucounts)
    U = U.assign(argmax_age=am, topk_age=tk.round(2), max_r=rmax.round(4), delta_r=dr.round(4))
    U.to_csv(args.out_dir / "sample_unit_mapping.csv")
    R, (am, tk, rmax, dr) = map_profiles(dcounts)
    D = D.assign(argmax_age=am, topk_age=tk.round(2), max_r=rmax.round(4), delta_r=dr.round(4))
    pd.DataFrame(R, index=D.index, columns=ages).rename_axis(columns="age").stack().rename("r") \
        .reset_index().to_csv(args.out_dir / "display_unit_corr_curves.csv", index=False)

    lo, hi, med = [], [], []
    for d in D.index:
        members = np.flatnonzero((U.display == d).to_numpy())
        est = np.empty(args.n_boot)
        for b in range(args.n_boot):
            if len(members) > 1:
                prof_b = ucounts[rng.choice(members, len(members))].sum(0)
            else:
                prof_b = dcounts[D.index.get_loc(d)]
            gb = gsel[rng.integers(0, len(gsel), len(gsel))]
            Rb = corr(logcpm(prof_b)[:, gb], prof[:, gb])
            est[b] = estimates(Rb, ages, args.top_k)[1][0]
        lo.append(np.percentile(est, 2.5)); hi.append(np.percentile(est, 97.5)); med.append(np.median(est))
    D = D.assign(topk_lo=lo, topk_hi=hi, topk_boot_median=med)
    D.to_csv(args.out_dir / "display_unit_mapping.csv")
    print(D[["n_cells", "n_units", "argmax_age", "topk_age", "topk_lo", "topk_hi", "max_r"]].round(1).to_string())

    cal = []
    for d, sd in F.groupby(args.ref_donor_col):
        if sd.n_cells.sum() < args.min_ref_cells or sd[args.ref_age_col].nunique() != 1:
            continue
        true = float(sd[args.ref_age_col].iloc[0])
        a_, p_, g_, _ = build_ref(exclude_donor=d)
        R_ = corr(logcpm(counts[sd.index].sum(0))[:, g_], p_[:, g_])
        am_, tk_, r_, _ = estimates(R_, a_, args.top_k)
        cal.append({"donor": d, "true_age": true, "age_in_grid": true in set(a_), "argmax_age": am_[0],
                    "topk_age": tk_[0], "max_r": r_[0], "n_cells": int(sd.n_cells.sum())})
    cal = pd.DataFrame(cal)
    if len(cal):
        cal["err_topk"] = cal.topk_age - cal.true_age
        cal["err_argmax"] = cal.argmax_age - cal.true_age
        cal.to_csv(args.out_dir / "calibration_lodo.csv", index=False)
        summ = {"n_donors": len(cal), "MAE_topk": cal.err_topk.abs().mean(), "MAE_argmax": cal.err_argmax.abs().mean(),
                "bias_topk": cal.err_topk.mean(), "spearman": cal[["true_age", "topk_age"]].corr("spearman").iloc[0, 1]}
        pd.Series(summ).to_csv(args.out_dir / "calibration_summary.csv", header=["value"])
        print(pd.Series(summ).round(2).to_string())


if __name__ == "__main__":
    main()
