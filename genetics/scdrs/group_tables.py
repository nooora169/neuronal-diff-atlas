#!/usr/bin/env python3
"""
Collect scDRS group results (<trait>.scdrs_group.<col>) into one long table.

P is computed from assoc_mcz (one-sided normal) rather than taken from
assoc_mcp, which has a floor of 1/(n_ctrl + 1). q = BH within trait across the
groups kept (--groups, default all), i.e. the same family as a per-trait LDSC
q-value. pct_fdr10 = % of a group's cells with per-cell FDR < 0.1.

Optionally compares with an LDSC long table (trait, group, statistic) by
Spearman correlation across groups, per trait.

    python group_tables.py --group-dir out/fine/cortex2d --by celltype --out celltype_assoc.csv
    python group_tables.py --group-dir out/fine/cortex2d --by pt_bin --ldsc ldsc_long.csv \\
        --ldsc-stat z --out ptbin_assoc.csv
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm, spearmanr
from statsmodels.stats.multitest import multipletests


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--group-dir", required=True, type=Path)
    ap.add_argument("--by", required=True, help="group column, i.e. the file suffix after .scdrs_group.")
    ap.add_argument("--traits", nargs="+", default=None, help="default: every trait with a file")
    ap.add_argument("--groups", nargs="+", default=None, help="groups in the BH family (default: all)")
    ap.add_argument("--ldsc", type=Path, default=None, help="csv with trait, group and --ldsc-stat columns")
    ap.add_argument("--ldsc-stat", default="z")
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()

    suffix = f".scdrs_group.{args.by}"
    files = sorted(args.group_dir.glob(f"*{suffix}"))
    traits = args.traits or [f.name[:-len(suffix)] for f in files]
    tabs = []
    for t in traits:
        g = pd.read_csv(args.group_dir / f"{t}{suffix}", sep="\t")
        g["group"] = g.group.astype(str)
        g.insert(0, "trait", t)
        tabs.append(g)
    g = pd.concat(tabs, ignore_index=True)
    g["p_mcz"] = norm.sf(g.assoc_mcz)
    g["in_family"] = g.group.isin(args.groups) if args.groups else True
    g["q_within_trait"] = np.nan
    for _, s in g[g.in_family].groupby("trait"):
        g.loc[s.index, "q_within_trait"] = multipletests(s.p_mcz, method="fdr_bh")[1]
    g["pct_fdr10"] = 100 * g["n_fdr_0.1"] / g.n_cell
    args.out.parent.mkdir(parents=True, exist_ok=True)
    g.to_csv(args.out, index=False)
    print(f"{len(traits)} traits x {g.group.nunique()} groups -> {args.out}")
    print(g[g.in_family & (g.q_within_trait < 0.05)].groupby("trait").size()
          .reindex(traits).fillna(0).astype(int).rename("groups at q < 0.05").to_string())

    if args.ldsc:
        ld = pd.read_csv(args.ldsc)
        ld["group"] = ld.group.astype(str)
        rows = []
        for t in traits:
            s = g[(g.trait == t) & g.in_family].set_index("group").assoc_mcz
            l = ld[ld.trait == t].set_index("group")[args.ldsc_stat].reindex(s.index)
            r, p = spearmanr(s, l, nan_policy="omit")
            rows.append({"trait": t, "n_groups": int(l.notna().sum()), "spearman": r, "p": p})
        cmp_ = pd.DataFrame(rows)
        f = args.out.with_name(args.out.stem + "_vs_ldsc.csv")
        cmp_.to_csv(f, index=False)
        print(cmp_.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
