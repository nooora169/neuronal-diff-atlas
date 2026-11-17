#!/usr/bin/env python3
"""
Sumstats munging without LDSC's munge_sumstats.py, for GWAS files that lack a
signed effect column. Renames columns, filters on P, MAF, INFO and
strand-ambiguous alleles, keeps SNPs in a reference list (e.g. HapMap3), and
writes SNP / Z / N / A1 / A2 for ldsc.py.

Z comes from --z-col, or BETA / SE. Without either it is derived from P as
sqrt(chi2.isf(P, 1)), which is never negative: the sign of the effect is lost.
That is fine for --h2-cts, which uses Z^2, but not for --rg. The script prints
a warning whenever it takes this path.

    python munge_sumstats_custom.py --sumstats gwas.tsv --out trait_munged \\
        --snp-col rsid --a1-col A1 --a2-col A2 --p-col p_value --override-n 361130 \\
        --merge-alleles w_hm3.snplist
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                  formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sumstats", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path, help="output prefix; writes <out>.sumstats")
    ap.add_argument("--snp-col", default="SNP")
    ap.add_argument("--a1-col", default="A1")
    ap.add_argument("--a2-col", default="A2")
    ap.add_argument("--p-col", default="P", help="used only if --z-col is not given")
    ap.add_argument("--z-col", default=None, help="a real signed Z-score column, if available")
    ap.add_argument("--beta-col", default=None, help="alternative to --z-col: BETA (needs --se-col too)")
    ap.add_argument("--se-col", default=None)
    ap.add_argument("--frq-col", default=None)
    ap.add_argument("--info-col", default=None)
    ap.add_argument("--n-col", default=None)
    ap.add_argument("--override-n", type=float, default=None,
                     help="use a fixed sample size instead of an N column")
    ap.add_argument("--maf-min", type=float, default=0.01)
    ap.add_argument("--info-min", type=float, default=0.9)
    ap.add_argument("--merge-alleles", type=Path, default=None,
                     help="reference SNP list (e.g. w_hm3.snplist), first whitespace-delimited column")
    args = ap.parse_args()

    if args.override_n is None and args.n_col is None:
        sys.exit("need either --n-col or --override-n")

    import numpy as np
    import pandas as pd
    from scipy.stats import chi2

    print(f"loading {args.sumstats}")
    df = pd.read_csv(args.sumstats, sep=None, engine="python", na_values=["#NA", "NA", "nan"])
    print(f"  {df.shape[0]:,} rows, columns: {list(df.columns)}")

    rename = {args.snp_col: "SNP", args.a1_col: "A1", args.a2_col: "A2"}
    if args.z_col:
        rename[args.z_col] = "Z"
    if args.beta_col:
        rename[args.beta_col] = "BETA"
    if args.se_col:
        rename[args.se_col] = "SE"
    if not args.z_col and not args.beta_col:
        rename[args.p_col] = "P"
    if args.frq_col:
        rename[args.frq_col] = "FRQ"
    if args.info_col:
        rename[args.info_col] = "INFO"
    if args.n_col:
        rename[args.n_col] = "N"
    df = df.rename(columns=rename)

    df["SNP"] = df["SNP"].astype(str).str.strip()
    df["A1"] = df["A1"].astype(str).str.upper()
    df["A2"] = df["A2"].astype(str).str.upper()

    n_before = len(df)
    if "P" in df.columns:
        df["P"] = pd.to_numeric(df["P"], errors="coerce")
        df = df[(df["P"] > 0) & (df["P"] <= 1)]
        print(f"  P-value filter: {len(df):,}/{n_before:,}")
    if "FRQ" in df.columns:
        n = len(df)
        df["FRQ"] = np.minimum(df["FRQ"], 1 - df["FRQ"])
        df = df[df["FRQ"] >= args.maf_min]
        print(f"  MAF>={args.maf_min} filter: {len(df):,}/{n:,}")
    if "INFO" in df.columns:
        n = len(df)
        df = df[df["INFO"] >= args.info_min]
        print(f"  INFO>={args.info_min} filter: {len(df):,}/{n:,}")

    n = len(df)
    ambiguous = {"AT", "TA", "CG", "GC"}
    df = df[~(df["A1"] + df["A2"]).isin(ambiguous)]
    print(f"  ambiguous-allele filter: {len(df):,}/{n:,}")

    if args.override_n is not None:
        df["N"] = args.override_n
    df = df.dropna(subset=[c for c in ["SNP", "A1", "A2", "N"] if c in df.columns])

    if args.merge_alleles:
        snplist = pd.read_csv(args.merge_alleles, sep=r"\s+", header=None)[0].astype(str).str.strip()
        n = len(df)
        df = df[df["SNP"].isin(set(snplist))]
        print(f"  merge-alleles filter ({args.merge_alleles.name}): {len(df):,}/{n:,}")

    if df.empty:
        sys.exit("no rows left after filtering; check column names and the merge-alleles list")

    if "Z" in df.columns:
        print("Z: read directly from --z-col (signed, valid for --h2-cts and --rg)")
    elif "BETA" in df.columns and "SE" in df.columns:
        df["Z"] = df["BETA"] / df["SE"]
        print("Z: computed as BETA/SE (signed, valid for --h2-cts and --rg)")
    else:
        df["Z"] = np.sqrt(chi2.isf(df["P"], 1))
        print("warning: Z derived from P as sqrt(chi2.isf(P, 1)) is unsigned; "
              "valid for --h2-cts, not for --rg",
              file=sys.stderr)

    out_cols = [c for c in ["SNP", "Z", "N", "A1", "A2"] if c in df.columns]
    out_path = Path(str(args.out) + ".sumstats")
    df[out_cols].to_csv(out_path, sep="\t", index=False)
    print(f"wrote {len(df):,} SNPs to {out_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
