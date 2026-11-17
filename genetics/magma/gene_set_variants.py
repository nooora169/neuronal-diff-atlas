#!/usr/bin/env python3
"""
Gene-set variants for scDRS sensitivity runs, from the MAGMA z-score table that
build_gene_sets.py writes (<prefix>.zscore.tsv). Same `scdrs munge-gs` call as
the main sets; only the number of genes or the gene universe changes.

  top<N>  top N genes by z, for each --sizes value
  noLD    top --n-max genes after removing genes that overlap long-range LD
          regions (default: MHC and the 17q21.31 inversion, GRCh37), where one
          association lifts many neighbouring genes

    python gene_set_variants.py --zscores gs/magma10kb.zscore.tsv --gene-loc NCBI37.3.gene.loc \\
        --sizes 500 2000 --out-dir gs/variants
"""
import argparse
import subprocess
import sys
from pathlib import Path

import pandas as pd

# chr, start, end (GRCh37)
LD_REGIONS = ["6:25000000-34000000", "17:43400000-44900000"]


def munge(scdrs_bin, zfile, out, n_max):
    r = subprocess.run([scdrs_bin, "munge-gs", str(out), "--zscore_file", str(zfile),
                        "--weight", "zscore", "--n_max", str(n_max)])
    if r.returncode:
        sys.exit(f"scdrs munge-gs failed for {out} ({r.returncode})")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--zscores", required=True, type=Path, help="GENE x trait MAGMA z table")
    ap.add_argument("--gene-loc", required=True, type=Path, help="the gene.loc used for the MAGMA annotation")
    ap.add_argument("--sizes", nargs="*", type=int, default=[500, 2000])
    ap.add_argument("--n-max", type=int, default=1000, help="genes per set for the noLD variant")
    ap.add_argument("--regions", nargs="*", default=LD_REGIONS, help="chr:start-end regions to drop for noLD")
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--scdrs-bin", default="scdrs")
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    for n in args.sizes:
        munge(args.scdrs_bin, args.zscores, args.out_dir / f"top{n}.gs", n)

    z = pd.read_csv(args.zscores, sep="\t")
    loc = pd.read_csv(args.gene_loc, sep=r"\s+", header=None,
                      names=["entrez", "chr", "start", "stop", "strand", "symbol"])
    loc["chr"] = loc.chr.astype(str)
    hit = pd.Series(False, index=loc.index)
    for r in args.regions:
        c, span = r.split(":")
        a, b = (float(x) for x in span.split("-"))
        hit |= (loc.chr == c) & (loc.stop > a) & (loc.start < b)
    drop = set(loc.symbol[hit])
    keep = z[~z.GENE.isin(drop)]
    zfile = args.out_dir / "zscores_noLD.tsv"
    keep.to_csv(zfile, sep="\t", index=False)
    print(f"noLD: removed {len(z) - len(keep)} of {len(z)} genes")
    for t in z.columns.drop("GENE"):
        top = z.set_index("GENE")[t].dropna().sort_values(ascending=False).head(args.n_max)
        print(f"  {t}: {top.index.isin(drop).sum()} of the top {args.n_max} genes in the removed regions")
    munge(args.scdrs_bin, zfile, args.out_dir / "noLD.gs", args.n_max)


if __name__ == "__main__":
    main()
