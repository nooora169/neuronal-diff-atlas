#!/usr/bin/env python3
"""
Cell-type composition comparison between two conditions (e.g. 2D and 3D), with
the sample as the unit of analysis. Proportions are arcsine-sqrt transformed
(as in propeller) and tested with OLS (unadjusted) and with a mixed model with a
random intercept per --cluster-col (e.g. source, donor or batch). A two-stage
cluster bootstrap gives a CI on the difference in mean (untransformed)
proportion. BH FDR is applied to each p-value column separately.

Input is a per-cell metadata table (CSV/TSV) with one row per cell: a sample
id, a condition, a cell-type label, and optionally a cluster id for the
random effect / bootstrap.

    python composition_test.py --metadata cells.csv --sample-col sample_id \\
        --cell-type-col cell_type --condition-col format \\
        --reference-level 3D --cluster-col source --out-dir composition/
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--metadata", required=True, type=Path, help="per-cell CSV/TSV")
    ap.add_argument("--sample-col", default="sample_id")
    ap.add_argument("--cell-type-col", default="cell_type")
    ap.add_argument("--condition-col", required=True, help="must have exactly two levels")
    ap.add_argument("--reference-level", required=True, help="the condition to subtract (e.g. '3D')")
    ap.add_argument("--cluster-col", default=None, help="random-effect / bootstrap cluster, e.g. donor or batch")
    ap.add_argument("--min-cells-per-sample", type=int, default=0)
    ap.add_argument("--n-bootstrap", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out-dir", required=True, type=Path)
    args = ap.parse_args()

    import numpy as np
    import pandas as pd
    from scipy import stats
    import statsmodels.formula.api as smf
    from statsmodels.stats.multitest import multipletests

    args.out_dir.mkdir(parents=True, exist_ok=True)
    sep = "\t" if args.metadata.suffix.lower() in (".tsv", ".txt") else ","
    md = pd.read_csv(args.metadata, sep=sep)

    levels = md[args.condition_col].dropna().unique().tolist()
    if len(levels) != 2:
        sys.exit(f"--condition-col must have exactly 2 levels, found {levels}")
    ref = args.reference_level
    if ref not in levels:
        sys.exit(f"--reference-level {ref!r} not in {levels}")
    other = [l for l in levels if l != ref][0]

    group_cols = [args.sample_col, args.condition_col] + ([args.cluster_col] if args.cluster_col else [])
    tab = md.groupby([args.sample_col, args.cell_type_col]).size().unstack(fill_value=0)
    meta = md.groupby(args.sample_col)[group_cols[1:]].first().reset_index() if len(group_cols) > 1 else \
        md.groupby(args.sample_col).size().reset_index(name="n")[[args.sample_col]]
    n_cells = tab.sum(1).rename("n_cells")
    prop = tab.div(tab.sum(1), axis=0)
    props = prop.reset_index().merge(n_cells.reset_index(), on=args.sample_col).merge(meta, on=args.sample_col)
    props = props[props.n_cells >= args.min_cells_per_sample].copy()

    cell_types = list(prop.columns)
    print(f"{len(props)} samples ({(props[args.condition_col]==other).sum()} {other} / "
          f"{(props[args.condition_col]==ref).sum()} {ref}), {len(cell_types)} cell types")

    rng = np.random.default_rng(args.seed)
    has_cluster = bool(args.cluster_col)

    def cluster_boot(df, ct):
        if has_cluster:
            by = {s: sub[ct].to_numpy() for s, sub in df.groupby(args.cluster_col)}
            sa, sb = df[df[args.condition_col] == other][args.cluster_col].unique(), \
                     df[df[args.condition_col] == ref][args.cluster_col].unique()
            out = np.empty(args.n_bootstrap)
            for i in range(args.n_bootstrap):
                a = np.concatenate([rng.choice(by[s], len(by[s]), True) for s in rng.choice(sa, len(sa))])
                b = np.concatenate([rng.choice(by[s], len(by[s]), True) for s in rng.choice(sb, len(sb))])
                out[i] = a.mean() - b.mean()
            return out
        a = df[df[args.condition_col] == other][ct].to_numpy()
        b = df[df[args.condition_col] == ref][ct].to_numpy()
        out = np.empty(args.n_bootstrap)
        for i in range(args.n_bootstrap):
            out[i] = rng.choice(a, len(a), True).mean() - rng.choice(b, len(b), True).mean()
        return out

    rows = []
    for ct in cell_types:
        d = props.copy()
        d["y"] = np.arcsin(np.sqrt(d[ct].clip(0, 1)))
        a, b = d[d[args.condition_col] == other], d[d[args.condition_col] == ref]
        if len(a) < 5 or len(b) < 5:
            rows.append({"cell_type": ct, "n_samples": {other: len(a), ref: len(b)},
                         "note": "fewer than 5 samples in a group, test not run"})
            continue
        formula = f"y ~ C({args.condition_col}, Treatment('{ref}'))"
        p_un = float(smf.ols(formula, d).fit().pvalues.iloc[1])
        p_adj, t_adj = np.nan, np.nan
        if has_cluster:
            try:
                m = smf.mixedlm(formula, d, groups=d[args.cluster_col]).fit()
                p_adj, t_adj = float(m.pvalues.iloc[1]), float(m.tvalues.iloc[1])
            except Exception:
                pass
        bs = cluster_boot(d, ct)
        rows.append({
            "cell_type": ct, "n_samples_" + other: len(a), "n_samples_" + ref: len(b),
            f"mean_prop_{other}": round(a[ct].mean(), 4), f"mean_prop_{ref}": round(b[ct].mean(), 4),
            "difference": round(a[ct].mean() - b[ct].mean(), 4),
            "CI_lower": round(np.percentile(bs, 2.5), 4), "CI_upper": round(np.percentile(bs, 97.5), 4),
            "p_value_unadjusted": round(p_un, 5),
            "p_value_cluster_adjusted": round(p_adj, 5) if p_adj == p_adj else np.nan,
            "note": "" if has_cluster else "no --cluster-col given; unadjusted test only",
        })
    res = pd.DataFrame(rows)
    for src, dst in [("p_value_unadjusted", "FDR_unadjusted"), ("p_value_cluster_adjusted", "FDR_cluster_adjusted")]:
        ok = res[src].notna() if src in res else pd.Series(False, index=res.index)
        res[dst] = np.nan
        if ok.any():
            res.loc[ok, dst] = multipletests(res.loc[ok, src], method="fdr_bh")[1].round(5)

    props.to_csv(args.out_dir / "sample_proportions.csv", index=False)
    res.to_csv(args.out_dir / "composition_test.csv", index=False)
    print(f"\nwrote {args.out_dir}/")
    print(res.to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
