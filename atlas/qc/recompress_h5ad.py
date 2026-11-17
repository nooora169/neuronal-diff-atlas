#!/usr/bin/env python3
"""
Rewrite an .h5ad with a gzip-compressed sparse X, without loading it. The
matrix is copied in chunks through h5py, so memory does not grow with file
size; the input file is not modified.

    python recompress_h5ad.py IN.h5ad OUT.h5ad [--level 4] [--float32] [--dry-run]

--float32 halves the value array. Integers are exact in float32 up to 2^24;
check the maximum reported by --dry-run first.

Index dtypes are kept: indptr must stay int64 once nnz exceeds 2^31, and
mismatched index dtypes break scipy.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import h5py
import numpy as np

CHUNK = 64 * 1024 * 1024


def matrix_group(f):
    if "X" not in f:
        return None
    X = f["X"]
    if isinstance(X, h5py.Group) and {"data", "indices", "indptr"} <= set(X):
        return X
    return None


def report(path: Path, f) -> None:
    X = matrix_group(f)
    if X is None:
        print(f"{path.name}: X is not sparse, nothing to do")
        return
    total = 0
    for k in ("data", "indices", "indptr"):
        d = X[k]
        stored = d.id.get_storage_size()
        total += stored
        print(f"  {k:8s} dtype={str(d.dtype):8s} n={d.shape[0]:>14,} stored={stored / 1e9:7.2f} GB  compression={d.compression}")
    nnz = X["data"].shape[0]
    print(f"  total {total / 1e9:.2f} GB, {total / max(nnz, 1):.2f} bytes/nonzero")
    sample = X["data"][: min(nnz, 2_000_000)]
    integral = bool(np.all(sample % 1 == 0))
    print(f"  values {sample.min()} .. {sample.max()}, integral={integral}")
    if integral and sample.max() < 2 ** 24:
        print("  --float32 is safe for these values")


def copy_dataset(src, dst_parent, name, level, dtype=None):
    n = src.shape[0]
    out_dtype = dtype if dtype is not None else src.dtype
    dst = dst_parent.create_dataset(name, shape=(n,), dtype=out_dtype, compression="gzip",
                                     compression_opts=level, chunks=(min(n, CHUNK),) if n else None)
    for i in range(0, n, CHUNK):
        j = min(i + CHUNK, n)
        dst[i:j] = src[i:j]
        print(f"\r    {name}: {j / max(n, 1) * 100:5.1f}%", end="", flush=True)
    print(f"\r    {name}: done      ")
    for k, v in src.attrs.items():
        dst.attrs[k] = v


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("src", type=Path)
    ap.add_argument("dst", type=Path, nargs="?")
    ap.add_argument("--level", type=int, default=4, help="gzip level 1-9 (default 4)")
    ap.add_argument("--float32", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    with h5py.File(args.src, "r") as f:
        print(f"{args.src}  ({args.src.stat().st_size / 1e9:.2f} GB on disk)")
        report(args.src, f)
        if args.dry_run:
            return 0
        if args.dst is None:
            print("\nOUT path required unless --dry-run", file=sys.stderr)
            return 2
        if args.dst.exists():
            print(f"\n{args.dst} exists; refusing to overwrite", file=sys.stderr)
            return 2

        X = matrix_group(f)
        if X is None:
            print("X is not sparse; not handled", file=sys.stderr)
            return 2

        print(f"\nwriting {args.dst} (gzip level {args.level}{', float32 values' if args.float32 else ''})")
        with h5py.File(args.dst, "w") as g:
            for k, v in f.attrs.items():
                g.attrs[k] = v
            for key in f.keys():
                if key == "X":
                    continue
                print(f"  copying /{key}")
                f.copy(key, g, name=key)

            gx = g.create_group("X")
            for k, v in X.attrs.items():
                gx.attrs[k] = v
            copy_dataset(X["data"], gx, "data", args.level, np.float32 if args.float32 else None)
            copy_dataset(X["indices"], gx, "indices", args.level)
            copy_dataset(X["indptr"], gx, "indptr", args.level)

    a, b = args.src.stat().st_size, args.dst.stat().st_size
    print(f"\n{a / 1e9:.2f} GB -> {b / 1e9:.2f} GB  ({a / max(b, 1):.1f}x smaller)")
    print(f"Check the output with: python inspect_h5ad.py {args.dst}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
