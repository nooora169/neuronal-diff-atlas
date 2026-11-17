#!/usr/bin/env python3
"""
Print every obs column with full value counts, listing first the columns whose
names suggest genotype, treatment, donor, timepoint, protocol or region. Reads
obs only through h5py.

    python profile_obs.py FILE.h5ad [FILE2.h5ad ...] [--top 40] [--cross batch]
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import h5py
import numpy as np

NULLISH = {"nan", "NaN", "NAN", "NA", "N/A", "null", "NULL", "None", "", "-"}
# lowercase "none" is a legitimate treatment level; "None" is a stringified null

INTERESTING = re.compile(
    r"genotype|geno|perturb|crispr|guide|sgrna|knock|_ko|ko_|\bko\b|wt|wildtype|"
    r"mutant|mutation|variant|allele|isogenic|"
    r"condition|treat|drug|compound|dose|stimul|dmso|vehicle|control|"
    r"disease|diagnos|disorder|status|case|phenotype|"
    r"sex|gender|age|pcw|week|day|time|stage|"
    r"line|clone|donor|individual|subject|"
    r"protocol|method|assay|chemistry|platform|library|"
    r"region|tissue|organ|fate|lineage",
    re.I,
)


def decode(a):
    if isinstance(a, np.ndarray) and a.dtype.kind in "SO":
        return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in a])
    return a


def attr(node, key, default=None):
    v = node.attrs.get(key, default)
    if isinstance(v, bytes):
        return v.decode()
    if isinstance(v, np.ndarray):
        if v.dtype.kind in "SO":
            return [x.decode() if isinstance(x, bytes) else str(x) for x in v]
        return [x.item() for x in v]
    return v


def _read_obs_node(node):
    if isinstance(node, h5py.Group):
        if "categories" in node:
            cats = node["categories"][:]
            cats = np.array([c.decode() if isinstance(c, bytes) else str(c) for c in cats], dtype=object)
            codes = node["codes"][:]
            out = np.full(codes.shape, None, dtype=object)
            ok = codes >= 0
            out[ok] = cats[codes[ok]]
            return out, "categorical", cats
        if "values" in node:
            vals = node["values"][:]
            if vals.dtype.kind in "SO":
                vals = np.array([v.decode() if isinstance(v, bytes) else str(v) for v in vals], dtype=object)
            out = np.asarray(vals, dtype=object)
            if "mask" in node:
                out = out.astype(object)
                out[np.asarray(node["mask"][:], dtype=bool)] = None
            return out, "nullable", None
        return np.array([], dtype=object), "unsupported-group", None
    arr = node[:]
    if getattr(arr, "dtype", None) is not None and arr.dtype.kind in "SO":
        arr = np.array([v.decode() if isinstance(v, bytes) else str(v) for v in arr], dtype=object)
    return arr, "dataset", None


def column_values(grp, key):
    """(labels, counts, kind, n_missing) for one obs column, or None if unreadable."""
    node = grp[key]
    try:
        if isinstance(node, h5py.Group) and "categories" in node:
            cats = decode(node["categories"][:])
            codes = node["codes"][:]
            counts = np.bincount(codes[codes >= 0], minlength=len(cats))
            return np.array([str(c) for c in cats]), counts, "categorical", int((codes < 0).sum())
        if isinstance(node, h5py.Group):
            vals, _, _ = _read_obs_node(node)
            nn = np.array([v for v in vals if v is not None], dtype=object)
            labels, counts = (np.unique(nn.astype(str), return_counts=True) if nn.size else (np.array([]), np.array([])))
            return labels, counts, "nullable", int(len(vals) - len(nn))
        arr = node[:]
        if getattr(arr, "dtype", None) is not None and arr.dtype.kind in "SO":
            s = decode(arr)
            labels, counts = np.unique(s, return_counts=True)
            return labels.astype(str), counts, "string", 0
        a = np.asarray(arr, dtype=float)
        finite = a[np.isfinite(a)]
        uniq, counts = np.unique(finite, return_counts=True)
        return np.array([f"{u:g}" for u in uniq]), counts, "numeric", int((~np.isfinite(a)).sum())
    except Exception:
        return None


def profile(path: Path, top: int, cross: str | None):
    with h5py.File(path, "r") as f:
        if "obs" not in f:
            print(f"{path.name}: no obs")
            return
        obs = f["obs"]
        index_key = attr(obs, "_index", "_index")
        n_obs = int(obs[index_key].shape[0])
        order = attr(obs, "column-order") or [k for k in obs.keys() if k != index_key]

        print("=" * 78)
        print(f"FILE  {path.name}")
        print(f"      {n_obs:,} cells, {len(order)} obs columns\n")

        cols = {}
        for key in order:
            if key not in obs:
                continue
            got = column_values(obs, key)
            if got:
                cols[key] = got

        flagged = [k for k in cols if INTERESTING.search(k)]
        if flagged:
            print("--- FLAGGED COLUMNS (matched on name) " + "-" * 39)
            print("    " + ", ".join(flagged) + "\n")

        for key in list(flagged) + [k for k in cols if k not in flagged]:
            labels, counts, kind, missing = cols[key]
            order_idx = np.argsort(-counts)
            n_lvl = len(labels)
            star = " *" if key in flagged else "  "
            print(f"{star}{key}   [{kind}, {n_lvl:,} distinct" + (f", {missing:,} missing" if missing else "") + "]")
            for i in order_idx[:top]:
                pct = counts[i] / max(n_obs, 1) * 100
                lab = labels[i]
                warn = "   <-- string, not a missing value" if str(lab).strip() in NULLISH else ""
                print(f"      {counts[i]:>12,}  {pct:5.1f}%  {lab}{warn}")
            if n_lvl > top:
                rest = counts[order_idx[top:]].sum()
                print(f"      {rest:>12,}  {rest / max(n_obs,1)*100:5.1f}%  ... {n_lvl - top:,} further levels")
            print()

        if cross and cross in cols and flagged:
            print(f"--- {cross.upper()} x each flagged column " + "-" * 36)
            g_lab, _, _, _ = cols[cross]
            gcol = obs[cross]
            gcodes = gcol["codes"][:] if isinstance(gcol, h5py.Group) else None
            if gcodes is None:
                print("    (cross column is not categorical; skipped)\n")
                return
            for key in flagged:
                if key == cross:
                    continue
                node = obs[key]
                if not (isinstance(node, h5py.Group) and "categories" in node):
                    continue
                kcats = decode(node["categories"][:])
                kcodes = node["codes"][:]
                if len(kcats) > 25:
                    continue
                print(f"  {cross} x {key}")
                for gi, gname in enumerate(g_lab):
                    m = gcodes == gi
                    if not m.any():
                        continue
                    sub = kcodes[m]
                    parts = [f"{kname}={int((sub == ki).sum()):,}" for ki, kname in enumerate(kcats) if (sub == ki).sum()]
                    print(f"      {gname:<24} " + ("  ".join(parts) if parts else "-"))
                print()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("files", nargs="+", type=Path)
    ap.add_argument("--top", type=int, default=40)
    ap.add_argument("--cross", default=None, help="cross-tabulate this categorical column against the flagged ones")
    args = ap.parse_args()
    for p in args.files:
        try:
            profile(p, args.top, args.cross)
        except Exception as exc:
            print(f"{p}: failed {exc.__class__.__name__}: {exc}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
