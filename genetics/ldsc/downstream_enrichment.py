#!/usr/bin/env python3
"""
FDR and figures for LDSC --h2-cts output laid out as one directory per group
(cell type or pseudotime bin), each with one <trait>*.cell_type_results.txt.
BH-FDR per trait across groups, then a significance heatmap, a line
plot per trait across groups, a z-score bar chart for one trait and a grouped
bar chart. For results with all groups in one file, use collect_results.py.

    python downstream_enrichment.py --results-dir results/pt_bins \\
        --group-order bin1 bin2 bin3 --primary-trait scz --out-dir figures/
"""
from __future__ import annotations

import argparse
import sys
from collections import defaultdict
from pathlib import Path


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                  formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results-dir", required=True, type=Path,
                     help="one subdirectory per group, each with *.cell_type_results.txt files")
    ap.add_argument("--group-order", nargs="+", default=None,
                     help="display order for groups; default is whatever's present, sorted")
    ap.add_argument("--primary-trait", default=None,
                     help="trait to draw a standalone z-score bar chart for, e.g. scz")
    ap.add_argument("--fdr-method", default="fdr_bh",
                     help="statsmodels multipletests method, e.g. fdr_bh or fdr_tsbh (two-stage)")
    ap.add_argument("--out-dir", required=True, type=Path)
    args = ap.parse_args()

    import numpy as np
    import pandas as pd
    import seaborn as sns
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from statsmodels.stats.multitest import multipletests

    matplotlib.rcParams["pdf.fonttype"] = 42
    matplotlib.rcParams["ps.fonttype"] = 42
    args.out_dir.mkdir(parents=True, exist_ok=True)

    group_dirs = sorted(d for d in args.results_dir.iterdir() if d.is_dir())
    if not group_dirs:
        sys.exit(f"no subdirectories in {args.results_dir}")

    entries, z_entries = [], []
    for gdir in group_dirs:
        group = gdir.name
        for f in gdir.glob("*.cell_type_results.txt"):
            df = pd.read_csv(f, sep="\t")
            trait = f.name.replace(".cell_type_results.txt", "").replace(".sumstats.gz", "")
            p = float(df.loc[0, "Coefficient_P_value"])
            entries.append((trait, group, p))
            coef = float(df.loc[0, "Coefficient"])
            se_col = next((c for c in df.columns if "std_error" in c.lower()), None)
            z_col = next((c for c in df.columns if "z" in c.lower() and "score" in c.lower()), None)
            z = float(df.loc[0, z_col]) if z_col else (coef / float(df.loc[0, se_col]) if se_col else np.nan)
            z_entries.append({"trait": trait, "group": group, "z": z})

    if not entries:
        sys.exit(f"no *.cell_type_results.txt files found under {args.results_dir}")

    group_order = args.group_order or sorted({g for _, g, _ in entries})

    trait_pvals, trait_idx = defaultdict(list), defaultdict(list)
    pvals_arr = np.array([p for _, _, p in entries])
    for i, (t, g, p) in enumerate(entries):
        trait_pvals[t].append(p)
        trait_idx[t].append(i)
    qvals_arr = np.full_like(pvals_arr, np.nan)
    for t, plist in trait_pvals.items():
        _, q = multipletests(plist, alpha=0.05, method=args.fdr_method)[:2]
        for i, qi in zip(trait_idx[t], q):
            qvals_arr[i] = qi

    def star(p):
        return "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else ""

    logp, logq, star_p, star_q = {}, {}, {}, {}
    for (trait, group, p), q in zip(entries, qvals_arr):
        for d in (logp, logq, star_p, star_q):
            d.setdefault(trait, {})
        logp[trait][group] = -np.log10(p) if p > 0 else np.nan
        logq[trait][group] = -np.log10(q) if q > 0 else np.nan
        star_p[trait][group] = star(p)
        star_q[trait][group] = star(q)

    heat_p = pd.DataFrame(logp).T.reindex(columns=group_order).dropna(how="all")
    heat_q = pd.DataFrame(logq).T.reindex(columns=group_order).loc[heat_p.index]
    annot_p = pd.DataFrame(star_p).T.reindex(columns=group_order).loc[heat_p.index]
    annot_q = pd.DataFrame(star_q).T.reindex(columns=group_order).loc[heat_p.index]
    traits = list(heat_q.index)
    n = len(group_order)
    x = np.arange(n) + 0.5

    def savefig(fig, name):
        fig.savefig(args.out_dir / f"{name}.pdf", bbox_inches="tight")
        fig.savefig(args.out_dir / f"{name}.png", dpi=300, bbox_inches="tight")
        plt.close(fig)
        print(f"wrote {name}")

    for heat, annot, label, name in [
        (heat_q, annot_q, r"$-\log_{10}(\mathrm{FDR}\ q)$", "fdr_heatmap"),
        (heat_p, annot_p, r"$-\log_{10}(P)$", "pvalue_heatmap_uncorrected"),
    ]:
        fig, ax = plt.subplots(figsize=(max(10, n * 0.6), max(6, len(traits) * 0.45)))
        sns.heatmap(heat.astype(float), annot=annot, fmt="", cmap="rocket_r",
                    linewidths=0.5, linecolor="gray", cbar_kws={"label": label}, ax=ax)
        ax.set(xlabel="", ylabel="Trait", title=args.results_dir.name)
        fig.tight_layout()
        savefig(fig, name)

    fig, ax = plt.subplots(figsize=(max(10, n * 0.6), 6))
    for t in traits:
        ax.plot(x, heat_q.loc[t, group_order].values, marker="o", markersize=4, label=t)
    ax.set_xticks(x); ax.set_xticklabels(group_order, rotation=45, ha="right")
    ax.set_ylabel(r"$-\log_{10}(\mathrm{FDR}\ q)$")
    ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1), frameon=False, fontsize=8)
    fig.tight_layout()
    savefig(fig, "lines_by_group")

    if args.primary_trait:
        zdf = pd.DataFrame(z_entries).pivot(index="trait", columns="group", values="z")
        if args.primary_trait in zdf.index:
            vals = zdf.loc[args.primary_trait, group_order].values.astype(float)
            fig, ax = plt.subplots(figsize=(max(10, n * 0.6), 5))
            ax.bar(x, vals, width=0.7)
            ax.axhline(0, color="black", linewidth=0.8)
            ax.set_xticks(x); ax.set_xticklabels(group_order, rotation=45, ha="right")
            ax.set_ylabel("LDSC coefficient z-score")
            ax.set_title(args.primary_trait)
            fig.tight_layout()
            savefig(fig, f"{args.primary_trait}_zscore_bars")
        else:
            print(f"--primary-trait {args.primary_trait!r} not found, skipping its bar chart",
                  file=sys.stderr)

    fig, ax = plt.subplots(figsize=(max(14, n * 1.2), 6))
    bar_w = 0.8 / max(len(traits), 1)
    for i, t in enumerate(traits):
        offsets = x - 0.4 + bar_w * (i + 0.5)
        ax.bar(offsets, np.nan_to_num(heat_q.loc[t, group_order].values.astype(float)),
               width=bar_w * 0.9, label=t)
    ax.set_xticks(x); ax.set_xticklabels(group_order, rotation=45, ha="right")
    ax.set_ylabel(r"$-\log_{10}(\mathrm{FDR}\ q)$")
    ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1), frameon=False, fontsize=8)
    fig.tight_layout()
    savefig(fig, "grouped_bars")

    print(f"\n{len(traits)} traits x {n} groups -> {args.out_dir}/")
    return 0


if __name__ == "__main__":
    sys.exit(main())
