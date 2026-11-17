#!/usr/bin/env python3
"""
Describe the contents of an .h5ad without loading it: where raw counts are (X,
raw/X or a layer), the normalisation of each matrix (counts, CP10K, CPM, log1p,
scaled), the embeddings and graphs, and obs columns whose missing values are
stored as strings such as "nan".

Reads through h5py and samples the matrices, so it needs only h5py and numpy
and runs in seconds on multi-GB files.

    python inspect_h5ad.py FILE.h5ad [FILE2.h5ad ...] [--json-dir DIR]

With --json-dir, also writes one JSON report per file for summarize_inspections.py.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

import h5py
import numpy as np

RNG = np.random.default_rng(0)
NULLISH = {"nan", "NaN", "NAN", "NA", "N/A", "null", "NULL", "None", "", "-"}
MAX_CAT_SHOWN = 8


def human(n: float) -> str:
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if abs(n) < 1024 or unit == "TB":
            return f"{n:,.1f} {unit}" if unit != "B" else f"{int(n)} B"
        n /= 1024
    return f"{n} B"


def attr(node, key, default=None):
    v = node.attrs.get(key, default)
    if isinstance(v, np.ndarray) and v.dtype.kind not in "SO":
        return [x.item() for x in v]
    if isinstance(v, bytes):
        return v.decode()
    if isinstance(v, np.ndarray) and v.dtype.kind in "SO":
        return [x.decode() if isinstance(x, bytes) else str(x) for x in v]
    return v


def decode(arr):
    if isinstance(arr, np.ndarray) and arr.dtype.kind in "SO":
        return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in arr])
    return arr


def matrix_kind(node) -> str | None:
    enc = attr(node, "encoding-type")
    if enc == "csr_matrix":
        return "csr"
    if enc == "csc_matrix":
        return "csc"
    if isinstance(node, h5py.Group) and {"data", "indices", "indptr"} <= set(node):
        shape = attr(node, "shape") or attr(node, "h5sparse_shape")
        if shape is not None:
            return "csr" if len(node["indptr"]) - 1 == shape[0] else "csc"
        return "csr"
    if isinstance(node, h5py.Dataset) and node.ndim == 2:
        return "dense"
    return None


def sample_values(node, kind, n_take=2_000_000):
    data = node["data"] if kind in ("csr", "csc") else node
    if kind in ("csr", "csc"):
        n = data.shape[0]
        if n <= n_take:
            return data[:], n
        start = int(RNG.integers(0, n - n_take))
        return data[start:start + n_take], n
    rows = min(node.shape[0], max(1, n_take // max(1, node.shape[1])))
    return node[:rows, :].ravel(), int(np.prod(node.shape))


def per_cell_sums(node, kind, n_rows=200):
    """(sum, sum-of-expm1) for a sample of cells. expm1-of-log1p sums back to
    ~10,000 for a log1p(CP10K) matrix, which has no useful raw cell sum."""
    try:
        if kind == "csr":
            indptr = node["indptr"][:]
            data = node["data"]
            n_obs = len(indptr) - 1
            idx = RNG.choice(n_obs, size=min(n_rows, n_obs), replace=False)
            raw, expd = [], []
            for i in sorted(idx):
                lo, hi = int(indptr[i]), int(indptr[i + 1])
                chunk = np.asarray(data[lo:hi], dtype=float) if hi > lo else np.zeros(0)
                raw.append(float(chunk.sum()))
                expd.append(float(np.expm1(np.clip(chunk, 0, 50)).sum()))
            return np.array(raw), np.array(expd)
        if kind == "dense":
            take = min(n_rows, node.shape[0])
            block = np.asarray(node[:take, :], dtype=float)
            return block.sum(axis=1), np.expm1(np.clip(block, 0, 50)).sum(axis=1)
    except Exception:
        return None, None
    return None, None


def classify(vals, cellsums, expsums, kind):
    v = np.asarray(vals)
    v = v[np.isfinite(v)]
    if v.size == 0:
        return "empty / all non-finite", {}

    stats = {"min": float(v.min()), "max": float(v.max()), "mean": float(v.mean()),
             "n_sampled": int(v.size), "dtype_is_int": bool(np.issubdtype(v.dtype, np.integer))}
    integral = bool(np.all(np.equal(np.mod(v, 1), 0)))
    stats["values_are_integral"] = integral

    med = None
    if cellsums is not None and cellsums.size:
        med = float(np.median(cellsums))
        stats["median_cell_sum"] = med
        stats["cell_sum_cv"] = float(np.std(cellsums) / (np.mean(cellsums) + 1e-12))
    if expsums is not None and expsums.size:
        stats["median_cell_sum_expm1"] = float(np.median(expsums))

    if stats["min"] < 0:
        return "scaled / z-scored (has negative values), not usable as counts", stats
    if integral and stats["max"] > 1:
        return "RAW INTEGER COUNTS", stats
    if med is not None and 9_000 <= med <= 11_000:
        return "normalised to CP10K, not log-transformed", stats
    if med is not None and 900_000 <= med <= 1_100_000:
        return "CPM, not log-transformed", stats
    if stats["max"] < 25:
        exp_med = stats.get("median_cell_sum_expm1")
        if exp_med is not None and 5_000 <= exp_med <= 5_000_000:
            return (f"LOG1P-TRANSFORMED (max {stats['max']:.2f}; expm1 cell sums "
                    f"~{exp_med:,.0f})"), stats
        hint = f" (median cell sum {med:,.0f})" if med is not None else ""
        return f"LOG-TRANSFORMED (max {stats['max']:.2f}){hint}", stats
    if med is not None:
        return f"float, non-integer, median cell sum {med:,.0f} - unrecognised normalisation", stats
    return "float, non-integer - unrecognised normalisation", stats


def describe_matrix(name, node, n_obs, n_var):
    kind = matrix_kind(node)
    if kind is None:
        return None
    if kind in ("csr", "csc"):
        shape = attr(node, "shape") or attr(node, "h5sparse_shape")
        shape = tuple(int(x) for x in shape) if shape is not None else (n_obs, n_var)
        nnz = int(node["data"].shape[0])
        dtype = str(node["data"].dtype)
        nbytes = sum(node[k].id.get_storage_size() for k in ("data", "indices", "indptr"))
    else:
        shape = tuple(int(x) for x in node.shape)
        nnz = None
        dtype = str(node.dtype)
        nbytes = node.id.get_storage_size()

    vals, _ = sample_values(node, kind)
    sums, expsums = per_cell_sums(node, kind)
    verdict, stats = classify(vals, sums, expsums, kind)
    dens = nnz / (shape[0] * shape[1]) if nnz is not None and shape[0] and shape[1] else None

    return {"name": name, "kind": kind, "shape": list(shape), "dtype": dtype,
            "nnz": nnz, "density": dens, "stored_bytes": int(nbytes),
            "verdict": verdict, "stats": stats, "is_counts": verdict.startswith("RAW INTEGER")}


def _read_obs_node(node):
    """anndata writes obs columns as categorical (categories+codes), pandas
    nullable (values+mask), or a plain dataset - handle all three."""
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


def describe_frame(grp):
    if grp is None:
        return []
    cols = []
    index_key = attr(grp, "_index", "_index")
    order = attr(grp, "column-order")
    if not order:
        order = [k for k in grp.keys() if k != index_key]
    for key in order:
        if key not in grp:
            continue
        node = grp[key]
        info = {"column": key}
        try:
            if isinstance(node, h5py.Group) and "values" in node and "categories" not in node:
                vals, _, _ = _read_obs_node(node)
                nn = [v for v in vals if v is not None]
                info["type"] = "nullable"
                info["pct_nan"] = float((len(vals) - len(nn)) / max(len(vals), 1) * 100)
                uniq = sorted({str(v) for v in nn})
                info["n_unique_in_sample"] = len(uniq)
                info["values_head"] = uniq[:MAX_CAT_SHOWN]
                bad = [u for u in uniq if u.strip() in NULLISH]
                if bad:
                    info["STRING_NAN_TRAP"] = bad
            elif isinstance(node, h5py.Group) and "categories" in node:
                cats = decode(node["categories"][:])
                codes = node["codes"]
                info["type"] = "categorical"
                info["n_categories"] = int(len(cats))
                info["categories_head"] = [str(c) for c in cats[:MAX_CAT_SHOWN]]
                sample = codes[: min(len(codes), 200_000)]
                info["pct_missing_code"] = float(np.mean(sample < 0) * 100)
                bad = [str(c) for c in cats if str(c).strip() in NULLISH]
                if bad:
                    info["STRING_NAN_TRAP"] = bad
            else:
                arr = node[: min(node.shape[0], 200_000)] if node.ndim else node[()]
                if getattr(arr, "dtype", None) is not None and arr.dtype.kind in "SO":
                    s = decode(arr)
                    uniq = np.unique(s)
                    info["type"] = "string"
                    info["n_unique_in_sample"] = int(uniq.size)
                    info["values_head"] = [str(x) for x in uniq[:MAX_CAT_SHOWN]]
                    bad = [str(x) for x in uniq if str(x).strip() in NULLISH]
                    if bad:
                        info["STRING_NAN_TRAP"] = bad
                else:
                    a = np.asarray(arr, dtype=float)
                    info["type"] = str(node.dtype)
                    finite = a[np.isfinite(a)]
                    info["pct_nan"] = float(np.mean(~np.isfinite(a)) * 100)
                    if finite.size:
                        info["min"] = float(finite.min())
                        info["max"] = float(finite.max())
                        info["n_unique_in_sample"] = int(np.unique(finite).size)
        except Exception as exc:
            info["type"] = f"<unreadable: {exc.__class__.__name__}>"
        cols.append(info)
    return cols


def inspect(path: Path) -> dict:
    rep = {"file": str(path), "size_bytes": path.stat().st_size}
    with h5py.File(path, "r") as f:
        rep["anndata_version"] = attr(f, "encoding-version")
        rep["encoding"] = attr(f, "encoding-type")

        n_obs = n_var = None
        if "obs" in f:
            idx = attr(f["obs"], "_index", "_index")
            if idx in f["obs"]:
                n_obs = int(f["obs"][idx].shape[0])
        if "var" in f:
            idx = attr(f["var"], "_index", "_index")
            if idx in f["var"]:
                n_var = int(f["var"][idx].shape[0])
        rep["n_obs"], rep["n_var"] = n_obs, n_var

        mats = []
        if "X" in f:
            m = describe_matrix("X", f["X"], n_obs, n_var)
            if m:
                mats.append(m)
        if "raw" in f and "X" in f["raw"]:
            m = describe_matrix("raw/X", f["raw"]["X"], n_obs, None)
            if m:
                mats.append(m)
        if "layers" in f:
            for k in f["layers"]:
                m = describe_matrix(f"layers/{k}", f["layers"][k], n_obs, n_var)
                if m:
                    mats.append(m)
        rep["matrices"] = mats

        rep["obsm"] = {k: (list(f["obsm"][k].shape) if hasattr(f["obsm"][k], "shape") else "group")
                       for k in f["obsm"]} if "obsm" in f else {}
        rep["varm"] = list(f["varm"].keys()) if "varm" in f else []
        rep["obsp"] = list(f["obsp"].keys()) if "obsp" in f else []
        rep["varp"] = list(f["varp"].keys()) if "varp" in f else []
        rep["uns"] = list(f["uns"].keys()) if "uns" in f else []

        rep["obs_columns"] = describe_frame(f.get("obs"))
        rep["var_columns"] = describe_frame(f.get("var"))

        rep["var_index_example"] = None
        if "var" in f:
            idx = attr(f["var"], "_index", "_index")
            if idx in f["var"]:
                head = decode(f["var"][idx][:5])
                rep["var_index_example"] = [str(x) for x in head]
                rep["var_index_looks_ensembl"] = bool(len(head) and str(head[0]).startswith("ENSG"))

    counts = [m["name"] for m in rep["matrices"] if m["is_counts"]]
    rep["raw_counts_at"] = counts
    rep["has_raw_counts"] = bool(counts)
    return rep


def emit(rep):
    p = print
    p("=" * 78)
    p(f"FILE  {rep['file']}")
    p(f"      {human(rep['size_bytes'])} on disk | anndata encoding {rep.get('encoding')} v{rep.get('anndata_version')}")
    p(f"      {rep['n_obs']:,} cells x {rep['n_var']:,} genes" if rep["n_obs"] and rep["n_var"] else "      shape unknown")
    p("")

    p("--- MATRICES " + "-" * 64)
    if not rep["matrices"]:
        p("  none found")
    for m in rep["matrices"]:
        dens = f"{m['density']*100:.2f}% dense" if m["density"] is not None else "dense array"
        nnz = f"{m['nnz']:,} nonzero, " if m["nnz"] is not None else ""
        p(f"  {m['name']:<24} {m['kind']:<6} {tuple(m['shape'])}  {m['dtype']}")
        p(f"  {'':<24} {nnz}{dens}, {human(m['stored_bytes'])} stored")
        s = m["stats"]
        lo_label = "nonzero min" if m["kind"] in ("csr", "csc") else "min"
        rng = (f"{lo_label} {s.get('min', float('nan')):.4g}  max {s.get('max', float('nan')):.4g}  "
               f"mean {s.get('mean', float('nan')):.4g}")
        if "median_cell_sum" in s:
            rng += f"  median cell sum {s['median_cell_sum']:,.1f}"
        p(f"  {'':<24} {rng}")
        p(f"  {'':<24} >> {m['verdict']}")
        p("")

    p("--- VERDICT " + "-" * 65)
    if rep["has_raw_counts"]:
        p(f"  RAW COUNTS: yes, at {', '.join(rep['raw_counts_at'])}")
    else:
        p("  RAW COUNTS: none found (no integer-valued matrix).")
        p("              Count-based methods (edgeR/DESeq2, scVI, scPoli, scCODA) cannot use this file as is.")
    other = [m["name"] for m in rep["matrices"] if not m["is_counts"]]
    if other:
        p(f"  OTHER USABLE MATRICES: {', '.join(other)}")
    if rep.get("var_index_looks_ensembl"):
        p("  GENE IDS: Ensembl (ENSG...); map to symbols before joining to a symbol-keyed object")
    elif rep.get("var_index_example"):
        p(f"  GENE IDS: symbols, e.g. {', '.join(rep['var_index_example'][:3])}")
    p("")

    p("--- EMBEDDINGS / GRAPHS " + "-" * 53)
    p(f"  obsm: {', '.join(f'{k}{tuple(v)}' if isinstance(v, list) else k for k, v in rep['obsm'].items()) or '(none)'}")
    p(f"  obsp: {', '.join(rep['obsp']) or '(none)'}")
    p(f"  varm: {', '.join(rep['varm']) or '(none)'}   varp: {', '.join(rep['varp']) or '(none)'}")
    p(f"  uns : {', '.join(rep['uns']) or '(none)'}")
    p("")

    p(f"--- OBS ({len(rep['obs_columns'])} columns) " + "-" * 50)
    for c in rep["obs_columns"]:
        bits = [f"{c['column']:<32}", f"{str(c.get('type')):<14}"]
        if "n_categories" in c:
            bits.append(f"{c['n_categories']:>6} cats")
        elif "n_unique_in_sample" in c:
            bits.append(f"{c['n_unique_in_sample']:>6} uniq")
        else:
            bits.append(" " * 11)
        if c.get("pct_nan"):
            bits.append(f"{c['pct_nan']:5.1f}% NaN")
        if c.get("pct_missing_code"):
            bits.append(f"{c['pct_missing_code']:5.1f}% unset")
        p("  " + "  ".join(bits))
        head = c.get("categories_head") or c.get("values_head")
        if head:
            p(f"      e.g. {', '.join(head[:MAX_CAT_SHOWN])}")
        if "STRING_NAN_TRAP" in c:
            p(f"      warning: category equal to the string {c['STRING_NAN_TRAP']}; .isna() does not")
            p(f"      count these cells and .dropna() keeps them.")
    p("")

    p(f"--- VAR ({len(rep['var_columns'])} columns) " + "-" * 50)
    for c in rep["var_columns"]:
        p(f"  {c['column']:<32}  {str(c.get('type'))}")
    p("")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("files", nargs="+")
    ap.add_argument("--json-dir", default=None)
    args = ap.parse_args()

    if args.json_dir:
        os.makedirs(args.json_dir, exist_ok=True)

    failed = 0
    for f in args.files:
        path = Path(f)
        try:
            rep = inspect(path)
        except Exception as exc:
            print("=" * 78)
            print(f"FILE  {path}")
            print(f"  UNREADABLE: {exc.__class__.__name__}: {exc}")
            print("  (a truncated download gives this error; check the byte count)")
            print("")
            failed += 1
            continue
        emit(rep)
        if args.json_dir:
            (Path(args.json_dir) / (path.stem + ".inspect.json")).write_text(json.dumps(rep, indent=2, default=str))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
