#!/usr/bin/env python3
"""
Summarise module scores per group (e.g. protocol x pseudotime bin): n cells,
mean score and SEM, fraction of cells with >= 2 module genes detected, and % of
cells above a reference-calibrated threshold (validate_modules.py), which is
comparable across modules where raw scores are not.

    python summarize_modules.py --scores invitro.module_scores.csv.gz --labels invitro_obs.csv \\
        --id-col cell --group-cols protocol bin --thresholds validation/module_validation.csv \\
        --out by_protocol_bin.csv
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def read_any(p):
    return pd.read_csv(p)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--scores", required=True, type=Path)
    ap.add_argument("--labels", required=True, type=Path)
    ap.add_argument("--id-col", default="cell")
    ap.add_argument("--group-cols", nargs="+", required=True)
    ap.add_argument("--thresholds", type=Path, default=None)
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()

    d = read_any(args.scores).merge(read_any(args.labels), left_on="cell", right_on=args.id_col)
    mods = [c.split("|", 1)[1] for c in d.columns if c.startswith("score|")]
    thr = pd.read_csv(args.thresholds).set_index("module").threshold if args.thresholds else pd.Series(dtype=float)
    rows = []
    for key, g in d.groupby(args.group_cols, observed=True):
        key = key if isinstance(key, tuple) else (key,)
        for m in mods:
            s = g[f"score|{m}"]
            rows.append({**dict(zip(args.group_cols, key)), "module": m, "n_cells": len(g), "mean_score": s.mean(),
                         "sem": s.std() / np.sqrt(len(s)), "frac_ge2_genes": (g[f"ndet|{m}"] >= 2).mean(),
                         "pct_above_threshold": 100 * (s > thr[m]).mean() if m in thr.index else np.nan})
    out = pd.DataFrame(rows)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.out, index=False)
    print(f"{len(out)} rows -> {args.out}")


if __name__ == "__main__":
    main()
