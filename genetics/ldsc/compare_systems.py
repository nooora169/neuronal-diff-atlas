#!/usr/bin/env python3
"""
Paired comparison of LDSC enrichment between model systems (e.g. 2D, 3D,
fetal), with traits as the paired unit.

Per trait, each system is summarised by one value: the coefficient of a chosen
cell type (--celltype SYSTEM=GROUP, e.g. the telencephalic excitatory neuron
of each system), or the maximum across that system's groups (--summary max).
Pairs of systems are compared by Wilcoxon signed-rank and paired t-test across
traits; Shapiro-Wilk on the differences and the share of the largest single
trait show whether a magnitude-based test is meaningful on that scale.
Negative-control traits (--exclude-traits) are left out of the tests.

Optional --class-map csv (class, system, group) adds matched-class pairs
pooled over traits (descriptive: pairs within a trait are not independent).

    python compare_systems.py --table ldsc_all.csv --celltype 2D=TelEN 3D=TelEN Fetal=EN \\
        --exclude-traits height --scale coef z scaled --out paired_tests.csv
"""
import argparse
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import shapiro, ttest_rel, wilcoxon


def paired(a, b):
    ok = ~(np.isnan(a) | np.isnan(b))
    a, b = a[ok], b[ok]
    if len(a) < 5:
        return {"n": len(a)}
    d = a - b
    return {"n": len(a), "median_diff": float(np.median(d)), "mean_diff": float(d.mean()),
            "frac_a_gt_b": float((d > 0).mean()), "wilcoxon_p": float(wilcoxon(a, b).pvalue),
            "t_p": float(ttest_rel(a, b).pvalue), "shapiro_p_diff": float(shapiro(d).pvalue),
            "largest_trait_share": float(np.abs(d).max() / np.abs(d).sum()) if np.abs(d).sum() else np.nan}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", required=True, type=Path, help="collect_results.py output")
    ap.add_argument("--celltype", nargs="*", default=[], metavar="SYSTEM=GROUP")
    ap.add_argument("--summary", choices=["celltype", "max", "both"], default="both")
    ap.add_argument("--scale", nargs="+", default=["coef", "z", "scaled"])
    ap.add_argument("--exclude-traits", nargs="*", default=[])
    ap.add_argument("--class-map", type=Path, default=None)
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()

    df = pd.read_csv(args.table)
    df = df[~df.trait.isin(args.exclude_traits)]
    systems = sorted(df.system.unique())
    ct = dict(x.split("=", 1) for x in args.celltype)
    rows = []
    for scale in args.scale:
        summaries = []
        if args.summary in ("celltype", "both") and ct:
            summaries.append(("celltype", pd.DataFrame({s: df[(df.system == s) & (df.group == ct[s])]
                                                        .set_index("trait")[scale] for s in ct})))
        if args.summary in ("max", "both"):
            summaries.append(("max", pd.DataFrame({s: df[df.system == s].groupby("trait")[scale].max()
                                                   for s in systems})))
        for how, T in summaries:
            for a, b in combinations(T.columns, 2):
                rows.append({"pairing": "trait", "summary": how, "scale": scale, "pair": f"{a} vs {b}",
                             **paired(T[a].to_numpy(float), T[b].to_numpy(float))})
        if args.class_map:
            cm = pd.read_csv(args.class_map)
            for a, b in combinations(systems, 2):
                P = []
                for cls, g in cm.groupby("class"):
                    m = dict(zip(g.system, g.group))
                    if a in m and b in m:
                        va = df[(df.system == a) & (df.group == m[a])].set_index("trait")[scale]
                        vb = df[(df.system == b) & (df.group == m[b])].set_index("trait")[scale]
                        j = va.index.intersection(vb.index)
                        P += list(zip(va[j], vb[j]))
                if P:
                    P = np.array(P, float)
                    rows.append({"pairing": "matched class (pooled)", "summary": "all shared classes",
                                 "scale": scale, "pair": f"{a} vs {b}", **paired(P[:, 0], P[:, 1])})
    out = pd.DataFrame(rows)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.out, index=False)
    print(out.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
