#!/usr/bin/env python3
"""
Write selected obs columns of an .h5ad to a gzipped CSV, reading obs only
through h5py.

    python export_obs_columns.py --h5ad atlas.h5ad --columns cell_type batch donor \\
        --out annotations.csv.gz
"""
from __future__ import annotations

import argparse
import csv
import gzip
import sys
from pathlib import Path

import h5py
import numpy as np


def attr(node, key, default=None):
    v = node.attrs.get(key, default)
    if isinstance(v, bytes):
        return v.decode()
    if isinstance(v, np.ndarray):
        if v.dtype.kind in "SO":
            return [x.decode() if isinstance(x, bytes) else str(x) for x in v]
        return [x.item() for x in v]
    return v


def as_str(node):
    if isinstance(node, h5py.Group) and "values" in node and "categories" not in node:
        # pandas nullable column (values + mask)
        vals = node["values"][:]
        out = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in vals], dtype=object)
        if "mask" in node:
            out[np.asarray(node["mask"][:], dtype=bool)] = ""
        return out
    if isinstance(node, h5py.Group) and "categories" in node:
        cats = np.array([c.decode() if isinstance(c, bytes) else str(c) for c in node["categories"][:]], dtype=object)
        codes = node["codes"][:]
        out = np.full(codes.shape, "", dtype=object)
        ok = codes >= 0
        out[ok] = cats[codes[ok]]
        return out
    a = node[:]
    if getattr(a, "dtype", None) is not None and a.dtype.kind in "SO":
        return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in a], dtype=object)
    return np.array([("" if not np.isfinite(x) else x) for x in a], dtype=object)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h5ad", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--columns", nargs="+", required=True)
    args = ap.parse_args()

    with h5py.File(args.h5ad, "r") as f:
        o = f["obs"]
        idx = as_str(o[attr(o, "_index", "_index")])
        got = {c: as_str(o[c]) for c in args.columns if c in o}
    missing = [c for c in args.columns if c not in got]
    print(f"{len(idx):,} cells; exporting {len(got)} columns")
    if missing:
        print(f"  not present, skipped: {', '.join(missing)}")
    if not got:
        sys.exit("none of --columns found in obs")

    cols = list(got)
    with gzip.open(args.out, "wt", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["cell_id"] + cols)
        for i in range(len(idx)):
            w.writerow([idx[i]] + [str(got[c][i]) for c in cols])
    print(f"wrote {args.out} ({args.out.stat().st_size / 1e6:.1f} MB)")
    for c in cols:
        n = int(sum(1 for x in got[c] if str(x).strip() not in ("", "nan", "None", "NA")))
        print(f"  {c:<22} {n:>10,} non-null")
    return 0


if __name__ == "__main__":
    sys.exit(main())
