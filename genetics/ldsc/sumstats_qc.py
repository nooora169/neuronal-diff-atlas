#!/usr/bin/env python3
"""
QC table for LDSC-munged sumstats, with a status per trait that later steps can
filter on (PASS / LOW_POWER / FAIL).

Per file: SNP count, median N, md5, and, when an `ldsc.py --h2` log is given
(<h2-log-dir>/<trait>.log), observed-scale h2, its z, lambda GC, mean chi^2 and
intercept. A file also fails if its Z vector matches another file
(|Spearman| > 0.99 on >= 100k shared SNPs, or the same md5): two GWAS
distributed under different names can be the same data.

  FAIL       fewer than --min-snps SNPs, identical to another file, or h2 z < 4 / no h2 log
  LOW_POWER  4 <= h2 z < 7
  PASS       h2 z >= 7

Edit the status column by hand to override a FAIL, and give the reason in 'note'.

    python sumstats_qc.py --sumstats munged/*.sumstats.gz --h2-log-dir h2/ --out qc_sumstats.tsv
"""
import argparse
import hashlib
import re
from pathlib import Path

import numpy as np
import pandas as pd


def md5(f):
    h = hashlib.md5()
    with open(f, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def h2_stats(log):
    if log is None or not log.exists():
        return {}
    t = log.read_text()
    out = {}
    if m := re.search(r"Total Observed scale h2: ([-\d.e]+) \(([-\d.e]+)\)", t):
        out |= {"h2": float(m[1]), "h2_se": float(m[2]), "h2_z": float(m[1]) / float(m[2])}
    if m := re.search(r"Lambda GC: ([-\d.e]+)", t):
        out["lambda_gc"] = float(m[1])
    if m := re.search(r"Mean Chi\^2: ([-\d.e]+)", t):
        out["mean_chi2"] = float(m[1])
    if m := re.search(r"Intercept: ([-\d.e]+) \(([-\d.e]+)\)", t):
        out["intercept"] = float(m[1])
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sumstats", nargs="+", required=True, type=Path, help="munged <trait>.sumstats.gz files")
    ap.add_argument("--compare", nargs="*", type=Path, default=[],
                    help="further munged files to check for duplicates (not given a status)")
    ap.add_argument("--h2-log-dir", type=Path, default=None, help="dir with <trait>.log from ldsc.py --h2")
    ap.add_argument("--min-snps", type=int, default=900_000)
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()

    trait = lambda f: f.name.removesuffix(".gz").removesuffix(".sumstats")
    load = lambda f: (pd.read_csv(f, sep="\t", usecols=["SNP", "Z", "N"]).dropna()
                      .drop_duplicates("SNP").set_index("SNP"))
    files = {trait(f): f for f in args.compare + args.sumstats}
    sums = {k: md5(f) for k, f in files.items()}
    zcache, rows = {}, []
    for f in args.sumstats:
        t = trait(f)
        d = load(f)
        log = args.h2_log_dir / f"{t}.log" if args.h2_log_dir else None
        r = {"trait": t, "n_snps": len(d), "n_median": float(d.N.median()), "md5": sums[t]} | h2_stats(log)
        same = []
        for k, fo in files.items():
            if k == t:
                continue
            if sums[k] == sums[t]:
                same.append(f"{k} (md5)")
                continue
            j = d.Z.to_frame().join(zcache.setdefault(k, load(fo).Z).rename("Zo"), how="inner")
            if len(j) >= 100_000 and abs(rho := j.Z.rank().corr(j.Zo.rank())) > 0.99:
                same.append(f"{k} (rho {rho:.4f})")
        r["identical_to"] = "; ".join(same)
        z = r.get("h2_z", np.nan)
        if r["n_snps"] < args.min_snps:
            r |= {"status": "FAIL", "note": f"fewer than {args.min_snps:,} SNPs"}
        elif same:
            r |= {"status": "FAIL", "note": "Z identical to another file"}
        elif not np.isfinite(z) or z < 4:
            r |= {"status": "FAIL", "note": "h2 z < 4, or no h2 log"}
        elif z < 7:
            r |= {"status": "LOW_POWER", "note": "4 <= h2 z < 7"}
        else:
            r |= {"status": "PASS", "note": ""}
        rows.append(r)
        print(f"{t:24s} {r['status']:9s} snps {r['n_snps']:>9,}  h2_z {z:6.1f}  {r['identical_to']}", flush=True)
    q = pd.DataFrame(rows)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    q.to_csv(args.out, sep="\t", index=False)
    print(q.status.value_counts().to_string())


if __name__ == "__main__":
    main()
