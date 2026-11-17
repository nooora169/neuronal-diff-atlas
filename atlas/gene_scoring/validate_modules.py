#!/usr/bin/env python3
"""
Positive-control check of gene modules on labelled reference cells (e.g. fetal),
and reference-calibrated positivity thresholds.

Tests csv, one row per module:
  module, group_col, positive (';'-separated values), negative (';'-separated),
  class_col and class_value (optional: restrict both sides to one class)
Pass = the positive group has the highest mean among positive and negative
groups, and AUROC (positive vs negative cells) >= --auc-min. Threshold = --q-neg quantile
of the score in negative cells; sensitivity = % positive cells above it.

    python validate_modules.py --scores ref.module_scores.csv.gz --labels ref_obs.csv \\
        --id-col cell --tests tests.csv --out-dir validation/
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score


def read_any(p):
    return pd.read_csv(p)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--scores", required=True, type=Path, help="score_modules.py output")
    ap.add_argument("--labels", required=True, type=Path, help="per-cell label table")
    ap.add_argument("--id-col", default="cell")
    ap.add_argument("--tests", required=True, type=Path)
    ap.add_argument("--auc-min", type=float, default=0.70)
    ap.add_argument("--q-neg", type=float, default=0.95)
    ap.add_argument("--out-dir", required=True, type=Path)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    d = read_any(args.scores).merge(read_any(args.labels), left_on="cell", right_on=args.id_col)
    tests = pd.read_csv(args.tests)
    for c in ("class_col", "class_value"):
        if c not in tests:
            tests[c] = ""
    tests = tests.fillna("")
    rows = []
    for t in tests.itertuples():
        s = f"score|{t.module}"
        x = d if not t.class_col else d[d[t.class_col].astype(str) == str(t.class_value)]
        pos_v, neg_v = t.positive.split(";"), t.negative.split(";")
        g = x[t.group_col].astype(str)
        pos, neg = x[g.isin(pos_v)], x[g.isin(neg_v)]
        y = np.r_[np.ones(len(pos)), np.zeros(len(neg))]
        auc = roc_auc_score(y, np.r_[pos[s], neg[s]]) if len(pos) and len(neg) else np.nan
        means = x[g.isin(pos_v + neg_v)].groupby(g)[s].mean().sort_values(ascending=False)
        thr = float(neg[s].quantile(args.q_neg))
        top_is_pos = means.index[0] in pos_v
        rows.append({"module": t.module, "positive": t.positive, "n_pos": len(pos), "n_neg": len(neg),
                     "top_group": means.index[0], "second_group": means.index[1] if len(means) > 1 else "",
                     "margin_vs_second": means.iloc[0] - means.iloc[1] if len(means) > 1 else np.nan,
                     "auroc": auc, "pass": bool(top_is_pos and auc >= args.auc_min),
                     "threshold": thr, "sensitivity_pct": 100 * float((pos[s] > thr).mean())})
    out = pd.DataFrame(rows)
    out.to_csv(args.out_dir / "module_validation.csv", index=False)
    print(out[["module", "top_group", "auroc", "pass", "threshold", "sensitivity_pct"]].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
