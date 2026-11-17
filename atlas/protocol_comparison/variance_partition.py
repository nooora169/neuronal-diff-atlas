#!/usr/bin/env python3
"""
Partition variance of a per-sample outcome into crossed random effects (REML,
statsmodels MixedLM variance components), e.g. how much of the fraction of
cells with the intended regional identity is explained by cell line, pool,
culture day, and dataset.

Outcome: either a numeric column (--y-col), or logit((k + 0.5) / (n - k + 0.5))
from a count of on-target cells k out of n (--k-col / --n-col). Samples with
n < --min-cells are dropped. Shares = component / (sum of components + residual).
Components need several levels each; with one level they are not identifiable.

    python variance_partition.py --table samples.csv --k-col n_on_target --n-col n_cells \\
        --components line pool day dataset --by protocol --out variance_partition.csv
"""
import argparse
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", required=True, type=Path)
    ap.add_argument("--y-col", default=None)
    ap.add_argument("--k-col", default=None)
    ap.add_argument("--n-col", default=None)
    ap.add_argument("--min-cells", type=int, default=30)
    ap.add_argument("--components", nargs="+", required=True, help="columns treated as crossed random intercepts")
    ap.add_argument("--by", default=None, help="fit separately per value of this column")
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()

    s = pd.read_csv(args.table)
    if args.y_col:
        s["y"] = s[args.y_col].astype(float)
    elif args.k_col and args.n_col:
        s = s[s[args.n_col] >= args.min_cells].copy()
        k, n = s[args.k_col].astype(float), s[args.n_col].astype(float)
        s["y"] = np.log((k + 0.5) / (n - k + 0.5))
    else:
        ap.error("give --y-col, or --k-col and --n-col")
    for c in args.components:
        s[c] = s[c].astype(str)

    rows = []
    for key, x in (s.groupby(args.by) if args.by else [("all", s)]):
        comps = [c for c in args.components if x[c].nunique() > 1]
        if not comps:
            print(f"{key}: no component with > 1 level, skipped")
            continue
        x = x.assign(one=1)
        vc = {c: f"0 + C({c})" for c in comps}
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            fit = smf.mixedlm("y ~ 1", x, groups="one", vc_formula=vc, re_formula="0").fit(reml=True, method="lbfgs")
        comp = dict(zip(fit.model.exog_vc.names, fit.vcomp))
        comp["residual"] = fit.scale
        tot = sum(comp.values())
        for c, v in comp.items():
            rows.append({"by": key, "component": c, "variance": v, "share_pct": 100 * v / tot,
                         "n_samples": len(x), "n_levels": x[c].nunique() if c in x else np.nan})
    out = pd.DataFrame(rows)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    out.round(4).to_csv(args.out, index=False)
    print(out.round(2).to_string(index=False))


if __name__ == "__main__":
    main()
