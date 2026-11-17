#!/usr/bin/env python3
"""
Collect LDSC --h2-cts results into one long table, with the derived columns
used for plotting and tests.

Accepts both layouts:
  <results-dir>/<group>/<trait>[.sumstats.gz].cell_type_results.txt  (one group per file)
  <results-dir>/<trait>[.sumstats.gz].cell_type_results.txt          (one row per group, Name column)

Columns added:
  z         coefficient / SE
  scaled       coefficient / max |coefficient| within trait (and --scale-within)
  q            BH across the groups of one trait in one system
  significant  q < 0.05 and coefficient > 0

    python collect_results.py --results-dir results/2d_cortex --system 2D --out ldsc_2d.csv
    python collect_results.py --results-dir results/2d_cortex results/3d_cortex --system 2D 3D \\
        --scale-within system --out ldsc_all.csv
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

SUFFIX = ".cell_type_results.txt"


def read_dir(d):
    rows = []
    for f in sorted(d.rglob(f"*{SUFFIX}")):
        trait = f.name[:-len(SUFFIX)].removesuffix(".sumstats.gz")
        t = pd.read_csv(f, sep="\t")
        names = t["Name"].astype(str) if len(t) > 1 or f.parent == d else pd.Series([f.parent.name])
        for name, r in zip(names, t.itertuples(index=False)):
            rows.append({"group": name, "trait": trait, "coef": r.Coefficient,
                         "se": r.Coefficient_std_error, "p": r.Coefficient_P_value})
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results-dir", nargs="+", required=True, type=Path)
    ap.add_argument("--system", nargs="+", default=None, help="one label per results dir")
    ap.add_argument("--exclude-groups", nargs="*", default=[])
    ap.add_argument("--scale-within", nargs="*", default=[],
                    help="columns besides trait to scale within, e.g. system (default: across systems)")
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()
    labels = args.system or [d.name for d in args.results_dir]
    if len(labels) != len(args.results_dir):
        ap.error("--system needs one label per results dir")

    df = pd.concat([read_dir(d).assign(system=s) for d, s in zip(args.results_dir, labels)], ignore_index=True)
    df = df[~df.group.isin(args.exclude_groups)].copy()
    scale_by = ["trait"] + [c for c in args.scale_within if c != "trait"]
    df["z"] = df.coef / df.se
    df["scaled"] = df.coef / df.groupby(scale_by).coef.transform(lambda v: np.abs(v).max())
    df["q"] = df.groupby(["trait", "system"]).p.transform(lambda p: multipletests(p, method="fdr_bh")[1])
    df["significant"] = (df.q < 0.05) & (df.coef > 0)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(args.out, index=False)
    print(f"{df.trait.nunique()} traits x {df.group.nunique()} groups x {df.system.nunique()} systems -> {args.out}")


if __name__ == "__main__":
    main()
