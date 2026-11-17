#!/usr/bin/env python3
"""
Intersect the gene spaces of several .h5ad objects that may be keyed by Ensembl
IDs or symbols. Each Ensembl-indexed object is mapped to symbols through its
own var symbol column (no external annotation). Prints pairwise overlap and the
running intersection in the order given. Reads var only.

    python gene_intersection.py fetal=fetal.h5ad organoid=organoid.h5ad \\
        --out genes_intersection.txt
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import h5py
import numpy as np

SYMBOL_COLS = ["feature_name", "Gene", "gene_symbols", "gene_symbol",
               "gene_name", "symbol", "SYMBOL", "gene_short_name"]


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
        vals = node["values"][:]
        if vals.dtype.kind in "SO":
            vals = np.array([v.decode() if isinstance(v, bytes) else str(v) for v in vals], dtype=object)
        out = np.asarray(vals, dtype=object)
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
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in node[:]], dtype=object)


def gene_symbols(path: Path):
    """(symbols, how, n_raw) for one object."""
    with h5py.File(path, "r") as f:
        var = f["var"]
        idx_key = attr(var, "_index", "_index")
        index = as_str(var[idx_key])
        n_raw = len(index)
        looks_ensembl = bool(len(index) and str(index[0]).startswith("ENSG"))
        if not looks_ensembl:
            return index, "index (symbols)", n_raw
        for c in SYMBOL_COLS:
            if c in var:
                syms = as_str(var[c])
                if len(syms) == n_raw:
                    return syms, f"var['{c}'] (Ensembl index mapped)", n_raw
        return index, "index (Ensembl, no symbol column found)", n_raw


def clean(sym):
    s = {str(x).strip() for x in sym}
    return {x for x in s if x and x.lower() not in ("nan", "none", "na", "")}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("objects", nargs="+", metavar="NAME=PATH")
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()

    sets, order = {}, []
    print(f"{'object':<16} {'genes':>8} {'unique':>8}  resolved via")
    for spec in args.objects:
        name, path = spec.split("=", 1)
        p = Path(path)
        if not p.exists():
            print(f"{name:<16} {'-':>8} {'-':>8}  MISSING: {p}")
            continue
        sym, how, n_raw = gene_symbols(p)
        s = clean(sym)
        sets[name] = s
        order.append(name)
        print(f"{name:<16} {n_raw:>8,} {len(s):>8,}  {how}")
        if "no symbol column" in how:
            print(f"{'':<16} {'':>8} {'':>8}  (will not intersect with symbol-keyed objects)")

    if len(sets) < 2:
        print("\nneed at least two readable objects")
        return 1

    print("\npairwise overlap (rows = % of the row object's genes found in the column)")
    print(f"{'':<16}" + "".join(f"{n[:9]:>11}" for n in order))
    for a in order:
        row = "".join(f"{len(sets[a] & sets[b]) / max(len(sets[a]), 1) * 100:>10.1f}%" for b in order)
        print(f"{a:<16}{row}")

    print("\nrunning intersection, in the order given:")
    running = None
    for n in order:
        running = sets[n] if running is None else running & sets[n]
        print(f"  after {n:<16} {len(running):>8,} genes")

    limiting = min(order, key=lambda n: len(sets[n]))
    print(f"\nsmallest single object: {limiting} at {len(sets[limiting]):,} genes")
    print(f"final intersection:     {len(running):,} genes ({len(running) / max(len(sets[limiting]), 1) * 100:.1f}% of it)")

    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text("\n".join(sorted(running)) + "\n")
        print(f"\nwrote {len(running):,} genes to {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
