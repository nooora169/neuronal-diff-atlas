#!/usr/bin/env python3
"""
Merge MAGMA <trait>.genes.out files into one gene x trait z-score table and
convert it to an scDRS .gs file (top-N genes by z, weight = z; `scdrs munge-gs`).

Entrez ids are mapped to symbols with the same gene.loc used for annotation
(column 6). Symbols that map to more than one Entrez id are dropped.

    python build_gene_sets.py --genes-out out/*.genes.out --gene-loc NCBI37.3.gene.loc \\
        --out-prefix gs/magma10kb --n-max 1000 [--h5ad atlas.h5ad]
"""
import argparse
import subprocess
import sys
from pathlib import Path

import pandas as pd


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genes-out", nargs="+", required=True, type=Path,
                    help="<trait>.genes.out files; trait = file name without .genes.out")
    ap.add_argument("--gene-loc", required=True, type=Path)
    ap.add_argument("--out-prefix", required=True, type=Path)
    ap.add_argument("--n-max", type=int, default=1000)
    ap.add_argument("--scdrs-bin", default="scdrs")
    ap.add_argument("--append-gs", nargs="*", type=Path, default=[],
                    help="other .gs files (e.g. rare_sets.gs) to add to <out-prefix>_all.gs")
    ap.add_argument("--h5ad", type=Path, default=None,
                    help="optional: report how many top genes are in this object's var_names")
    args = ap.parse_args()

    loc = pd.read_csv(args.gene_loc, sep=r"\s+", header=None,
                      names=["GENE", "chr", "start", "end", "strand", "symbol"])
    sym = loc.set_index("GENE").symbol

    z = {}
    for f in args.genes_out:
        g = pd.read_csv(f, sep=r"\s+")
        z[f.name.removesuffix(".genes.out")] = g.set_index(g.GENE.map(sym)).ZSTAT
    zt = pd.DataFrame(z)
    zt = zt[zt.index.notna() & ~zt.index.duplicated(keep=False)]
    zt.index.name = "GENE"

    args.out_prefix.parent.mkdir(parents=True, exist_ok=True)
    zfile = Path(f"{args.out_prefix}.zscore.tsv")
    gs = Path(f"{args.out_prefix}_top{args.n_max}.gs")
    zt.reset_index().to_csv(zfile, sep="\t", index=False)
    r = subprocess.run([args.scdrs_bin, "munge-gs", str(gs), "--zscore_file", str(zfile),
                        "--weight", "zscore", "--n_max", str(args.n_max)])
    if r.returncode:
        sys.exit(f"scdrs munge-gs failed ({r.returncode})")

    genes = None
    if args.h5ad:
        import h5py
        with h5py.File(args.h5ad, "r") as f:
            v = f["var"]
            genes = {x.decode() if isinstance(x, bytes) else x for x in v[v.attrs["_index"]][:]}
    print(f"\n{'trait':<28}{'genes':>7}{'top z range':>16}" + (f"{'in h5ad':>9}" if genes else ""))
    for t in zt:
        top = zt[t].dropna().sort_values(ascending=False).head(args.n_max)
        line = f"{t:<28}{zt[t].notna().sum():>7}{top.min():>8.2f}-{top.max():<7.2f}"
        if genes:
            line += f"{top.index.isin(genes).sum():>9}"
        print(line)
    print(f"\nwrote {zfile}\nwrote {gs}")

    if args.append_gs:
        parts = [pd.read_csv(gs, sep="\t")] + [pd.read_csv(f, sep="\t") for f in args.append_gs]
        allgs = pd.concat(parts, ignore_index=True)
        dup = allgs.TRAIT[allgs.TRAIT.duplicated()].tolist()
        if dup:
            sys.exit(f"set names occur in more than one .gs file: {dup}")
        out = Path(f"{args.out_prefix}_all.gs")
        allgs.to_csv(out, sep="\t", index=False)
        print(f"wrote {out} ({len(allgs)} sets)")


if __name__ == "__main__":
    main()
