#!/usr/bin/env python3
"""
Collapse the per-file JSON reports of inspect_h5ad.py --json-dir into one
markdown summary: whether each object has raw counts and where, the
normalisation of every matrix, and obs columns with null-like string categories.

    python summarize_inspections.py JSON_DIR > SUMMARY.md
"""
import argparse
import json
import sys
from pathlib import Path


def human(n):
    for u in ("B", "KB", "MB", "GB", "TB"):
        if abs(n) < 1024 or u == "TB":
            return f"{n:.1f} {u}"
        n /= 1024


def main(d):
    reps = [json.loads(p.read_text()) for p in sorted(Path(d).glob("*.inspect.json"))]
    if not reps:
        print(f"No reports found in {d}")
        return 1

    print("# What is in each object\n")
    print(f"Generated from {len(reps)} inspection reports.\n")
    print("| file | cells | genes | size | raw counts? | where | other matrices |")
    print("|---|---:|---:|---:|---|---|---|")
    for r in reps:
        name = Path(r["file"]).name
        other = ", ".join(f"`{m['name']}`" for m in r["matrices"] if not m["is_counts"])
        where = ", ".join(f"`{w}`" for w in r["raw_counts_at"]) or "-"
        flag = "yes" if r["has_raw_counts"] else "no"
        print(f"| `{name}` | {r['n_obs'] or 0:,} | {r['n_var'] or 0:,} | {human(r['size_bytes'])} | {flag} | {where} | {other or '-'} |")

    print("\n## Normalisation of every matrix\n")
    for r in reps:
        print(f"### `{Path(r['file']).name}`\n")
        for m in r["matrices"]:
            print(f"- `{m['name']}` ({m['kind']}, {m['dtype']}): {m['verdict']}")
        emb = ", ".join(f"`{k}`" for k in r.get("obsm", {}))
        print(f"- embeddings: {emb or '(none)'}\n")

    traps = [(Path(r["file"]).name, c["column"], c["STRING_NAN_TRAP"])
             for r in reps for c in r.get("obs_columns", []) if "STRING_NAN_TRAP" in c]
    print('## Columns with null-like string categories\n')
    if traps:
        print('`.isna()` does not count these and `.dropna()` keeps the rows.\n')
        print("| file | column | offending categories |")
        print("|---|---|---|")
        for f, col, bad in traps:
            print(f"| `{f}` | `{col}` | {', '.join(repr(b) for b in bad)} |")
    else:
        print("None found.")
    print()
    return 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("json_dir", nargs="?", default=".", help="directory of *.inspect.json files")
    sys.exit(main(ap.parse_args().json_dir))
