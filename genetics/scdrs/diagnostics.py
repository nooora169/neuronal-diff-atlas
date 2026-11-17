#!/usr/bin/env python3
"""
Checks for non-specific scDRS signal: is a group's score driven by the trait,
or by batch and gene-length capture shared across traits?

  trait_corr.csv         cell-level correlation of norm scores between traits; first-PC share
  geneset_length.csv     median span of each trait's gene set vs all genes in the z-score table
  batch_by_group_<t>.csv mean per-cell z by batch x group, for the traits in --show
  length_bias.csv        per-cell Spearman of z with a long-minus-short gene index (needs --h5ad)

A negative-control trait (e.g. height) that shows the same group pattern as the
disease traits, or a strong cell-level correlation between z and the
long-gene index, points at a technical component; see score_matched_controls.py.

    python diagnostics.py --score-dir out/default/cortex2d --cells cells.csv.gz --id-col cell_id \\
        --group-col pt_bin --batch-col dataset --gs magma10kb_top1000.gs \\
        --gene-loc NCBI37.3.gene.loc --zscores magma10kb.zscore.tsv --h5ad scdrs_cortex2d.h5ad \\
        --show scz mdd height --out-dir diagnostics/
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--score-dir", required=True, type=Path, help="<trait>.score.gz or .full_score.gz files")
    ap.add_argument("--cells", required=True, type=Path)
    ap.add_argument("--id-col", required=True)
    ap.add_argument("--group-col", required=True)
    ap.add_argument("--batch-col", required=True)
    ap.add_argument("--gs", required=True, type=Path)
    ap.add_argument("--gene-loc", required=True, type=Path, help="Entrez chr start end strand symbol")
    ap.add_argument("--zscores", type=Path, default=None,
                    help="gene x trait MAGMA z table; its genes form the length background")
    ap.add_argument("--h5ad", type=Path, default=None, help="scoring object, for the per-cell length index")
    ap.add_argument("--show", nargs="+", default=None, help="traits for the batch x group tables")
    ap.add_argument("--out-dir", required=True, type=Path)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    files = sorted(args.score_dir.glob("*.score.gz")) or sorted(args.score_dir.glob("*.full_score.gz"))
    trait_of = lambda f: f.name.split(".score.gz")[0].split(".full_score.gz")[0]
    Z = pd.DataFrame({trait_of(f): pd.read_csv(f, sep="\t", index_col=0).zscore for f in files})
    NS = pd.DataFrame({trait_of(f): pd.read_csv(f, sep="\t", index_col=0).norm_score for f in files})
    cells = pd.read_csv(args.cells, dtype={args.id_col: str}).set_index(args.id_col).reindex(Z.index)
    print(f"{len(Z):,} cells x {Z.shape[1]} traits")

    C = NS.corr()
    ev = np.linalg.eigvalsh(C.to_numpy())[::-1]
    C.to_csv(args.out_dir / "trait_corr.csv")
    print(f"first PC of norm scores: {ev[0] / ev.sum():.0%} of variance")

    gl = pd.read_csv(args.gene_loc, sep=r"\s+", header=None, names=["entrez", "chr", "start", "stop", "strand", "symbol"])
    span = (gl.stop - gl.start + 1).groupby(gl.symbol).max()
    gs = pd.read_csv(args.gs, sep="\t").set_index("TRAIT").GENESET
    sets = {t: [x.split(":")[0] for x in gs[t].split(",")] for t in gs.index}
    bg = span.reindex(pd.read_csv(args.zscores, sep="\t", index_col=0).index).dropna() if args.zscores else span
    rows = {t: {"n": len(g), "median_kb": span.reindex(g).median() / 1e3,
                "pct_gt_500kb": 100 * (span.reindex(g) > 5e5).mean(),
                "pct_top_length_quintile": 100 * (span.reindex(g) > bg.quantile(0.8)).mean()} for t, g in sets.items()}
    rows["background"] = {"n": len(bg), "median_kb": bg.median() / 1e3, "pct_gt_500kb": 100 * (bg > 5e5).mean(),
                          "pct_top_length_quintile": 20.0}
    L = pd.DataFrame(rows).T
    L.to_csv(args.out_dir / "geneset_length.csv")
    print(L.round(1).to_string())

    for t in args.show or list(Z.columns)[:3]:
        m = (pd.concat([cells[[args.group_col, args.batch_col]], Z[t].rename("z")], axis=1)
             .pivot_table(index=args.batch_col, columns=args.group_col, values="z", aggfunc="mean"))
        m.to_csv(args.out_dir / f"batch_by_group_{t}.csv")

    if args.h5ad:
        import anndata as ad
        a = ad.read_h5ad(args.h5ad)
        a = a[Z.index]
        X = a.X.tocsr() if hasattr(a.X, "tocsr") else a.X
        tot = np.asarray(X.sum(1)).ravel()
        g = span.reindex(a.var_names)
        ok = g.notna().to_numpy()
        qlo, qhi = g[ok].quantile([0.2, 0.8])
        lo = np.flatnonzero(ok & (g.to_numpy() <= qlo))
        hi = np.flatnonzero(ok & (g.to_numpy() >= qhi))
        # share of counts in long minus short genes, on raw counts
        idx = (np.asarray(X[:, hi].sum(1)).ravel() - np.asarray(X[:, lo].sum(1)).ravel()) / np.maximum(tot, 1)
        r = pd.concat([pd.Series(idx, index=Z.index, name="long_minus_short"), Z], axis=1).corr("spearman")
        out = r["long_minus_short"].drop("long_minus_short").rename("spearman_with_z").to_frame()
        out.to_csv(args.out_dir / "length_bias.csv")
        print(out.round(2).to_string())
        b = pd.concat([cells[args.batch_col], pd.Series(idx, index=Z.index, name="long_minus_short")], axis=1)
        b.groupby(args.batch_col).long_minus_short.describe().to_csv(args.out_dir / "length_bias_by_batch.csv")


if __name__ == "__main__":
    main()
