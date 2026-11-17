#!/usr/bin/env python3
"""
Per-sample correlation (Pearson and Spearman, log1p CPM) to a reference
profile, compared between two conditions (e.g. 2D and 3D against a fetal
reference). Reports the difference in medians with a two-stage cluster-bootstrap
CI, a mixed model (random intercept per --cluster-col), optionally a model
adjusted for per-sample covariates, a TOST equivalence test against --margin,
and the minimum detectable difference (80% power, two-sided alpha 0.05). TOST
and the minimum detectable difference use cluster-level means.

Input is the output of build_pseudobulk.py. Groups sharing a --sample-col value
are summed into one profile; the reference profile is the sum of all groups
with --condition-col equal to --reference-condition.

    python fidelity_equivalence_test.py --counts-npz pseudobulk_counts.npz \\
        --groups-csv pseudobulk_groups.csv --sample-col sample_id \\
        --condition-col format --reference-condition fetal \\
        --test-conditions 2D 3D --cluster-col source --margin 0.05 \\
        --out-dir fidelity/
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path


def cpm_log1p(counts_row):
    import numpy as np
    total = counts_row.sum()
    return np.log1p(counts_row / total * 1e6) if total > 0 else None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--counts-npz", required=True, type=Path)
    ap.add_argument("--groups-csv", required=True, type=Path)
    ap.add_argument("--sample-col", required=True, help="groups-csv column identifying rows to sum per sample")
    ap.add_argument("--condition-col", required=True)
    ap.add_argument("--reference-condition", required=True, help="condition whose groups are summed into the reference profile, e.g. fetal")
    ap.add_argument("--test-conditions", nargs=2, required=True, metavar=("OTHER", "REF_LEVEL"),
                     help="the two conditions to compare, e.g. 2D 3D; the second is the baseline")
    ap.add_argument("--cluster-col", default=None, help="random-effect / bootstrap cluster, e.g. donor or batch")
    ap.add_argument("--gene-set", action="append", default=[], metavar="NAME=path.txt",
                     help="also test on a named gene list (repeatable); 'all_genes' is always run")
    ap.add_argument("--adjust-cols", nargs="*", default=[],
                     help="categorical per-sample covariates added to the mixed model (e.g. differentiation fate)")
    ap.add_argument("--adjust-numeric-cols", nargs="*", default=[],
                     help="numeric per-sample covariates (e.g. culture day); samples missing any are dropped")
    ap.add_argument("--margin", type=float, default=None, help="TOST equivalence margin; skip TOST if omitted")
    ap.add_argument("--min-cells-per-sample", type=int, default=0)
    ap.add_argument("--n-bootstrap", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out-dir", required=True, type=Path)
    args = ap.parse_args()

    import numpy as np
    import pandas as pd
    from scipy import stats
    import statsmodels.formula.api as smf

    args.out_dir.mkdir(parents=True, exist_ok=True)
    other, ref = args.test_conditions

    z = np.load(args.counts_npz, allow_pickle=True)
    counts, groups, genes = z["counts"].astype(np.float64), z["groups"], np.array([str(x) for x in z["genes"]])
    g = pd.read_csv(args.groups_csv)
    if len(g) != len(groups):
        sys.exit("groups-csv and counts-npz have different row counts; use files from the same build_pseudobulk.py run")

    def profile(mask):
        return cpm_log1p(counts[np.asarray(mask)].sum(0))

    is_ref_condition = g[args.condition_col].astype(str).eq(args.reference_condition).to_numpy()
    if not is_ref_condition.any():
        sys.exit(f"no rows with {args.condition_col}=={args.reference_condition!r}")
    reference_profile = profile(is_ref_condition)

    feature_sets = {"all_genes": np.ones(len(genes), bool)}
    for spec in args.gene_set:
        name, path = spec.split("=", 1)
        wanted = set(Path(path).read_text().split())
        feature_sets[name] = np.isin(genes, list(wanted))

    iv = g[g[args.condition_col].isin([other, ref])]
    recs = []
    for sid, sub in iv.groupby(args.sample_col):
        m = np.zeros(len(g), bool)
        m[sub.index.to_numpy()] = True
        if sub.n_cells.sum() < args.min_cells_per_sample:
            continue
        p = profile(m)
        base = {args.sample_col: sid, args.condition_col: sub[args.condition_col].iloc[0],
                "n_cells": int(sub.n_cells.sum())}
        if args.cluster_col:
            base[args.cluster_col] = sub[args.cluster_col].iloc[0]
        for c in args.adjust_cols + args.adjust_numeric_cols:
            base[c] = sub[c].iloc[0]
        for fname, fm in feature_sets.items():
            if fm.sum() < 10:
                continue
            a, b = p[fm], reference_profile[fm]
            base[f"pearson__{fname}"] = float(stats.pearsonr(a, b)[0])
            base[f"spearman__{fname}"] = float(stats.spearmanr(a, b)[0])
        recs.append(base)
    per = pd.DataFrame(recs)
    per.to_csv(args.out_dir / "per_sample.csv", index=False)
    print(f"{len(per)} samples: {(per[args.condition_col]==other).sum()} {other} / "
          f"{(per[args.condition_col]==ref).sum()} {ref}")

    rng = np.random.default_rng(args.seed)
    has_cluster = bool(args.cluster_col)

    def cluster_boot(df, valcol):
        if has_cluster:
            by = {s: sub[valcol].to_numpy() for s, sub in df.groupby(args.cluster_col)}
            sa = df[df[args.condition_col] == other][args.cluster_col].unique()
            sb = df[df[args.condition_col] == ref][args.cluster_col].unique()
            out = np.empty(args.n_bootstrap)
            for i in range(args.n_bootstrap):
                a = np.concatenate([rng.choice(by[s], len(by[s]), True) for s in rng.choice(sa, len(sa))])
                b = np.concatenate([rng.choice(by[s], len(by[s]), True) for s in rng.choice(sb, len(sb))])
                out[i] = np.median(a) - np.median(b)
            return out
        a = df[df[args.condition_col] == other][valcol].to_numpy()
        b = df[df[args.condition_col] == ref][valcol].to_numpy()
        out = np.empty(args.n_bootstrap)
        for i in range(args.n_bootstrap):
            out[i] = np.median(rng.choice(a, len(a), True)) - np.median(rng.choice(b, len(b), True))
        return out

    def tost(df, valcol, margin):
        if has_cluster:
            sm = df.groupby([args.cluster_col, args.condition_col])[valcol].mean().reset_index()
        else:
            sm = df[[args.condition_col, valcol]].copy()
        a = sm[sm[args.condition_col] == other][valcol].to_numpy()
        b = sm[sm[args.condition_col] == ref][valcol].to_numpy()
        if len(a) < 2 or len(b) < 2:
            return np.nan
        d = a.mean() - b.mean()
        se = np.sqrt(a.var(ddof=1) / len(a) + b.var(ddof=1) / len(b))
        dfree = len(a) + len(b) - 2
        p_lo = stats.t.sf((d + margin) / se, dfree)
        p_hi = stats.t.cdf((d - margin) / se, dfree)
        return float(max(p_lo, p_hi))

    def min_detectable_diff(df, valcol):
        if has_cluster:
            sm = df.groupby([args.cluster_col, args.condition_col])[valcol].mean().reset_index()
        else:
            sm = df[[args.condition_col, valcol]].copy()
        a = sm[sm[args.condition_col] == other][valcol]
        b = sm[sm[args.condition_col] == ref][valcol]
        if len(a) < 2 or len(b) < 2:
            return np.nan
        return float((1.959964 + 0.8416212) * np.sqrt(a.var(ddof=1) / len(a) + b.var(ddof=1) / len(b)))

    rows = []
    for fname in feature_sets:
        for meth in ["pearson", "spearman"]:
            c = f"{meth}__{fname}"
            if c not in per:
                continue
            d = per.dropna(subset=[c])
            a, b = d[d[args.condition_col] == other], d[d[args.condition_col] == ref]
            if len(a) < 5 or len(b) < 5:
                rows.append({"feature_set": fname, "method": meth, "note": "fewer than 5 samples, test not run"})
                continue
            bs = cluster_boot(d, c)
            row = {
                "feature_set": fname, "method": meth,
                "n_samples_" + other: len(a), "n_samples_" + ref: len(b),
                f"median_r_{other}": round(a[c].median(), 4), f"median_r_{ref}": round(b[c].median(), 4),
                "difference": round(a[c].median() - b[c].median(), 4),
                "CI_lower": round(np.percentile(bs, 2.5), 4), "CI_upper": round(np.percentile(bs, 97.5), 4),
                "min_detectable_difference": round(min_detectable_diff(d, c), 4),
            }
            if has_cluster:
                try:
                    m = smf.mixedlm(f"{c} ~ C({args.condition_col}, Treatment('{ref}'))", d,
                                     groups=d[args.cluster_col]).fit()
                    row["mixed_model_coef"] = round(float(m.params.iloc[1]), 4)
                    row["mixed_model_p"] = float(m.pvalues.iloc[1])
                except Exception as e:
                    row["mixed_model_coef"] = np.nan
                    row["note"] = f"mixed model failed: {type(e).__name__}"
                adj = args.adjust_cols + args.adjust_numeric_cols
                if adj:
                    da = d.dropna(subset=adj)
                    f = (f"{c} ~ C({args.condition_col}, Treatment('{ref}'))"
                         + "".join(f" + C({x})" for x in args.adjust_cols)
                         + "".join(f" + {x}" for x in args.adjust_numeric_cols))
                    try:
                        m = smf.mixedlm(f, da, groups=da[args.cluster_col]).fit()
                        k = [x for x in m.params.index if args.condition_col in x][0]
                        lo, hi = m.conf_int().loc[k]
                        row.update({"adjusted_coef": round(float(m.params[k]), 4), "adjusted_lo": round(float(lo), 4),
                                    "adjusted_hi": round(float(hi), 4), "adjusted_p": float(m.pvalues[k]),
                                    "adjusted_n": len(da)})
                    except Exception as e:
                        row["adjusted_note"] = f"adjusted model failed: {type(e).__name__}"
            if args.margin is not None:
                p = tost(d, c, args.margin)
                row["TOST_margin"] = args.margin
                row["TOST_p"] = round(p, 4) if p == p else np.nan
                row["TOST_equivalent"] = (p < 0.05) if p == p else None
            rows.append(row)

    res = pd.DataFrame(rows)
    res.to_csv(args.out_dir / "fidelity_equivalence.csv", index=False)
    print(f"\nwrote {args.out_dir}/")
    print(res.to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
