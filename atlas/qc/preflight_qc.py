#!/usr/bin/env python3
"""
Checks to run before an integration or training job: obs_names uniqueness,
cells per batch, label coverage, donors per batch, timepoint coverage per batch,
null-like string categories (e.g. "nan") and single-value columns. Exits 1 if
any problem is found.

    python preflight_qc.py --h5ad pilot.h5ad
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h5ad", required=True, type=Path)
    ap.add_argument("--cell-type-col", default="cell_type")
    ap.add_argument("--donor-col", default="donor")
    ap.add_argument("--batch-col", default="batch")
    ap.add_argument("--timepoint-col", default=None,
                     help="e.g. a days/hours-since-differentiation column, checked for harmonisation across batches")
    args = ap.parse_args()

    import warnings
    warnings.filterwarnings("ignore")
    import pandas as pd
    import anndata as ad

    adata = ad.read_h5ad(args.h5ad, backed="r")
    obs = adata.obs
    print(f"{adata.n_obs:,} cells x {adata.n_vars:,} genes\n")

    problems = []
    bc = args.batch_col

    print("=== 1. obs_names uniqueness ===")
    dup = obs.index.duplicated().sum()
    if dup:
        problems.append(f"{dup} duplicate obs_names")
        print(f"  FAIL: {dup} duplicate obs_names")
    else:
        print(f"  OK: all {adata.n_obs:,} obs_names unique")

    print(f"\n=== 2. cells per batch ({bc}) ===")
    if bc in obs:
        print(obs[bc].value_counts().to_string())
    else:
        problems.append(f"no {bc!r} column")
        print(f"  FAIL: no {bc!r} column")

    ctk = args.cell_type_col
    print(f"\n=== 3. cell type ({ctk}) ===")
    if ctk in obs:
        n_labelled = int(obs[ctk].notna().sum())
        print(f"  {obs[ctk].nunique()} distinct types, {n_labelled:,}/{adata.n_obs:,} labelled ({n_labelled/adata.n_obs*100:.1f}%)")
        print(obs[ctk].value_counts().head(20).to_string())
        if bc in obs:
            print("\n  per-batch labelled fraction (%):")
            frac = obs.groupby(bc, observed=True)[ctk].apply(lambda s: s.notna().mean() * 100)
            print(frac.sort_values().to_string())
            low = frac[frac < 50]
            if len(low):
                problems.append(f"batches under 50% {ctk} coverage: {list(low.index)}")
    else:
        problems.append(f"no {ctk!r} column")
        print(f"  FAIL: no {ctk!r} column")

    dcol = args.donor_col
    print(f"\n=== 4. donors ({dcol}) ===")
    if dcol in obs:
        print(f"  {obs[dcol].nunique()} distinct values overall")
        if bc in obs:
            print(obs.groupby(bc, observed=True)[dcol].nunique().to_string())
    else:
        print(f"  ({dcol!r} not present)")

    if args.timepoint_col:
        tc = args.timepoint_col
        print(f"\n=== 5. {tc}, per batch ===")
        if tc in obs:
            tv = pd.to_numeric(obs[tc], errors="coerce")
            n_na = int(tv.isna().sum())
            if n_na:
                print(f"  note: {n_na:,}/{adata.n_obs:,} cells have no {tc} at all")
            if bc in obs:
                summary = pd.DataFrame({tc: tv, bc: obs[bc]}).groupby(bc, observed=True)[tc]
                print(summary.agg(["count", "min", "max", "nunique"]).to_string())
                all_na = [b for b, c in summary.apply(lambda s: s.notna().sum()).items() if c == 0]
                if all_na:
                    problems.append(f"batches with no {tc} values: {all_na}")
                    print(f"  FAIL: batches with zero {tc} values: {all_na}")
        else:
            problems.append(f"no {tc!r} column")
            print(f"  FAIL: no {tc!r} column")

    print("\n=== 6. general red flags ===")
    EMPTY_STRINGS = {"nan", "none", "na", "<na>", ""}
    for col in obs.columns:
        s = obs[col]
        if str(s.dtype) in ("category", "object"):
            vals = set(str(v).strip().lower() for v in (s.cat.categories if str(s.dtype) == "category" else s.unique()))
            bad = vals & EMPTY_STRINGS
            if bad:
                print(f"  {col}: null-like string categories {bad} (not caught by .isna())")
                problems.append(f"{col} has literal null-like string categories")
    single_value = [c for c in obs.columns if obs[c].nunique(dropna=True) == 1 and obs[c].notna().any()]
    if single_value:
        print(f"  columns with a single non-missing value: {single_value}")

    print(f"\n{'='*60}")
    if problems:
        print(f"PREFLIGHT: {len(problems)} problem(s) found:")
        for p in problems:
            print(f"  - {p}")
        return 1
    print("PREFLIGHT: no problems found.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
