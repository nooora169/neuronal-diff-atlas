#!/usr/bin/env python3
"""
Tests of mapped fetal age against culture day, and of neurons against
progenitors. The replicate is the sample unit (sample x class).

  progression  mapped_age ~ culture_day + is_neuron + (1 | dataset); with one
               dataset, OLS with sample-clustered SEs
  permutation  culture day shuffled among samples within dataset (both classes of
               a sample move together); statistic = OLS culture-day coefficient
               with dataset fixed effects + is_neuron
  contrast     mapped_age ~ is_neuron + C(dataset x day) + (1 | sample), and a
               paired Wilcoxon on within-sample neuron - progenitor differences
  spearman     culture day vs mapped age within each dataset x class

Input: a table with one row per sample unit (e.g. sample_unit_mapping.csv joined
to its sample metadata).

    python mapping_tests.py --table units.csv --age-col topk_age --day-col culture_day \\
        --dataset-col dataset --sample-col sample --class-col cls \\
        --progenitor-label NPC --neuron-label neuron --lineage-col lineage --out-dir tests/
"""
import argparse
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", required=True, type=Path)
    ap.add_argument("--age-col", required=True)
    ap.add_argument("--day-col", required=True)
    ap.add_argument("--dataset-col", required=True)
    ap.add_argument("--sample-col", required=True)
    ap.add_argument("--class-col", required=True)
    ap.add_argument("--progenitor-label", default="NPC")
    ap.add_argument("--neuron-label", default="neuron")
    ap.add_argument("--lineage-col", default=None, help="also test within each lineage")
    ap.add_argument("--n-perm", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out-dir", required=True, type=Path)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    warnings.filterwarnings("ignore")
    rng = np.random.default_rng(args.seed)

    t = pd.read_csv(args.table)
    d0 = t[t[args.class_col].isin([args.progenitor_label, args.neuron_label])].dropna(subset=[args.age_col, args.day_col])
    d0 = pd.DataFrame({"age": d0[args.age_col].astype(float), "day": d0[args.day_col].astype(float),
                       "dataset": d0[args.dataset_col].astype(str), "sample": d0[args.sample_col].astype(str),
                       "is_neuron": (d0[args.class_col] == args.neuron_label).astype(int),
                       "cls": d0[args.class_col].astype(str),
                       "lineage": d0[args.lineage_col].astype(str) if args.lineage_col else "all"})
    d0["cond"] = d0.dataset + "_" + d0.day.astype(int).astype(str)

    def design(d, day):
        cols = [np.ones(len(d)), day, d.is_neuron.to_numpy(float)]
        cols += [(d.dataset == b).to_numpy(float) for b in sorted(d.dataset.unique())[1:]]
        return np.column_stack(cols)

    def slope(y, Xm):
        return np.linalg.lstsq(Xm, y, rcond=None)[0][1]

    def perm_p(d):
        y = d.age.to_numpy()
        obs = slope(y, design(d, d.day.to_numpy()))
        s_day = d.groupby("sample").day.first()
        s_ds = d.groupby("sample").dataset.first()
        null = np.empty(args.n_perm)
        for i in range(args.n_perm):
            p = s_day.copy()
            for _, ids in s_ds.groupby(s_ds).groups.items():
                p[ids] = rng.permutation(s_day[ids].to_numpy())
            null[i] = slope(y, design(d, d["sample"].map(p).to_numpy(float)))
        return obs, (1 + np.sum(np.abs(null) >= abs(obs))) / (args.n_perm + 1)

    def progression(d):
        if d.dataset.nunique() > 1:
            m = smf.mixedlm("age ~ day + is_neuron", d, groups=d["dataset"]).fit(reml=True)
            kind = "mixed (1|dataset)"
        else:
            m = smf.ols("age ~ day + is_neuron", d).fit(cov_type="cluster", cov_kwds={"groups": d["sample"]})
            kind = "OLS, sample-clustered"
        ci = m.conf_int().loc["day"]
        return {"model": kind, "slope_per_10d": 10 * m.params["day"], "slope_lo": 10 * ci[0],
                "slope_hi": 10 * ci[1], "p": m.pvalues["day"], "neuron_coef": m.params["is_neuron"],
                "neuron_p": m.pvalues["is_neuron"]}

    def contrast(d):
        try:
            m = smf.mixedlm("age ~ is_neuron + C(cond)", d, groups=d["sample"]).fit(reml=True)
            kind = "mixed (1|sample), dataset x day fixed"
        except Exception:
            m = smf.ols("age ~ is_neuron + C(cond)", d).fit(cov_type="cluster", cov_kwds={"groups": d["sample"]})
            kind = "OLS, sample-clustered"
        ci = m.conf_int().loc["is_neuron"]
        w = d.pivot_table(index="sample", columns="is_neuron", values="age").dropna()
        diff = (w[1] - w[0]) if {0, 1} <= set(w.columns) else pd.Series(dtype=float)
        pw = stats.wilcoxon(diff).pvalue if len(diff) >= 5 and (diff != 0).any() else np.nan
        return {"model": kind, "neuron_minus_progenitor": m.params["is_neuron"], "lo": ci[0], "hi": ci[1],
                "p": m.pvalues["is_neuron"], "n_pairs": len(diff),
                "median_paired_diff": diff.median() if len(diff) else np.nan, "wilcoxon_p": pw}

    prog, cont = [], []
    subsets = [("all", d0)] + (list(d0.groupby("lineage")) if args.lineage_col else [])
    for name, d in subsets:
        obs, pp = perm_p(d)
        prog.append({"subset": name, "n_units": len(d), "n_datasets": d.dataset.nunique(), **progression(d),
                     "perm_slope_per_10d": 10 * obs, "perm_p": pp})
        cont.append({"subset": name, **contrast(d)})
    spear = []
    for (b, c), ds in d0.groupby(["dataset", "cls"]):
        if ds.day.nunique() > 1:
            rho, p = stats.spearmanr(ds.day, ds.age)
            spear.append({"dataset": b, "class": c, "n_units": len(ds), "n_days": ds.day.nunique(),
                          "spearman_rho": rho, "p": p})
    for name, df in (("progression", prog), ("neuron_vs_progenitor", cont), ("within_dataset_spearman", spear)):
        df = pd.DataFrame(df)
        df.round(5).to_csv(args.out_dir / f"tests_{name}.csv", index=False)
        print(f"\n{name}\n{df.round(3).to_string(index=False)}")


if __name__ == "__main__":
    main()
