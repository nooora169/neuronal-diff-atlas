#!/usr/bin/env python3
"""
MAGMA --pval input (SNP P N) for one trait.

From LDSC munged sumstats (SNP, Z, N): P = 2 * Phi(-|Z|). From any other table,
name the SNP / P / N columns. Non-rsID SNPs are dropped because the 1000G
reference .bim is keyed on rsIDs; SNPs that appear more than once are dropped
entirely rather than resolved arbitrarily.

    python prepare_pval_input.py --sumstats scz.sumstats.gz --format ldsc --out scz.pval.txt
    python prepare_pval_input.py --sumstats pd.tsv --format table --snp-col rsid \\
        --p-col p --n-col n --out pd.pval.txt
    python prepare_pval_input.py --sumstats x.tsv --format table --p-col P --n 100000 --out x.pval.txt
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sumstats", required=True, type=Path)
    ap.add_argument("--format", choices=["ldsc", "table"], default="ldsc")
    ap.add_argument("--snp-col", default="SNP")
    ap.add_argument("--p-col", default="P", help="table format only")
    ap.add_argument("--n-col", default="N")
    ap.add_argument("--n", type=float, default=None, help="constant N when the file has no N column")
    ap.add_argument("--sep", default="\t")
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()

    d = pd.read_csv(args.sumstats, sep=args.sep)
    n0 = len(d)
    if args.n is not None:
        d["_N"] = args.n
    else:
        d["_N"] = d[args.n_col]
    if args.format == "ldsc":
        d = d.dropna(subset=["Z", "_N"])
        d["_P"] = 2 * norm.sf(np.abs(d["Z"].to_numpy(float)))
    else:
        d = d.dropna(subset=[args.p_col, "_N"])
        d["_P"] = d[args.p_col].astype(float)
    d = d.rename(columns={args.snp_col: "_SNP"})
    d = d[d["_SNP"].astype(str).str.startswith("rs")].drop_duplicates("_SNP", keep=False)
    out = pd.DataFrame({"SNP": d["_SNP"].to_numpy(),
                        "P": np.clip(d["_P"].to_numpy(), 1e-300, 1),
                        "N": d["_N"].round().astype(int).to_numpy()})
    if out.empty:
        sys.exit("no rows left - check column names and that SNP ids are rsIDs")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.out, sep="\t", index=False)
    print(f"{args.sumstats.name}: {n0:,} -> {len(out):,} SNPs; median N {int(out.N.median()):,}; "
          f"min P {out.P.min():.2e} -> {args.out}")


if __name__ == "__main__":
    main()
