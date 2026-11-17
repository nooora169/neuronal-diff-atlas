#!/usr/bin/env python3
"""
Score every cell for a curated gene list with scanpy.tl.score_genes (Tirosh et
al. 2016: mean expression of the list minus that of expression-matched control
genes), after normalize_total (1e4) and log1p. Intended for curated gene panels;
GWAS-derived gene sets go through genetics/scdrs/.

    python score_gene_set.py --h5ad atlas.h5ad --genes panel.txt \\
        --score-name DD_score --group-cols cell_type region --out-dir dd_score/

--genes is a plain text file, one gene symbol per line.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h5ad", required=True, type=Path, help="raw-count anndata")
    ap.add_argument("--genes", required=True, type=Path, help="one gene symbol per line")
    ap.add_argument("--score-name", default="module_score")
    ap.add_argument("--group-cols", nargs="+", default=[], help="obs columns to summarize the score by")
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--ctrl-size", type=int, default=50)
    ap.add_argument("--n-bins", type=int, default=25)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    import numpy as np
    import pandas as pd
    import scanpy as sc
    import anndata as ad
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    args.out_dir.mkdir(parents=True, exist_ok=True)
    fig_dir = args.out_dir / "figures"
    fig_dir.mkdir(exist_ok=True)

    gene_list = [g.strip() for g in args.genes.read_text().splitlines() if g.strip()]
    print(f"gene panel: {len(gene_list)} genes")

    adata = ad.read_h5ad(args.h5ad)
    matched = [g for g in gene_list if g in set(adata.var_names)]
    print(f"matched to this object's {adata.n_vars} genes: {len(matched)}/{len(gene_list)} ({100*len(matched)/len(gene_list):.1f}%)")
    if not matched:
        sys.exit("no genes matched; check the gene symbol convention")

    adata_norm = adata.copy()
    sc.pp.normalize_total(adata_norm, target_sum=1e4)
    sc.pp.log1p(adata_norm)
    sc.tl.score_genes(adata_norm, gene_list=matched, score_name=args.score_name,
                       ctrl_size=args.ctrl_size, n_bins=args.n_bins, random_state=args.seed)
    adata.obs[args.score_name] = adata_norm.obs[args.score_name].values
    scores = adata.obs[args.score_name]
    print(f"{args.score_name}: mean={scores.mean():.4f} sd={scores.std():.4f} min={scores.min():.4f} max={scores.max():.4f}")

    per_cell_path = args.out_dir / "score_per_cell.csv"
    adata.obs[[args.score_name] + args.group_cols].to_csv(per_cell_path)
    print(f"wrote {per_cell_path}")

    if args.group_cols:
        long_rows = []
        for col in args.group_cols:
            g = adata.obs.groupby(col, observed=True)[args.score_name].agg(mean="mean", sd="std", n="count").reset_index()
            g = g.rename(columns={col: "group"}).sort_values("mean", ascending=False)
            g.insert(0, "grouping", col)
            long_rows.append(g)
        summary = pd.concat(long_rows, ignore_index=True)
        summary_path = args.out_dir / "score_group_summary.csv"
        summary.to_csv(summary_path, index=False)
        print(f"wrote {summary_path}")

    if "X_umap" in adata.obsm:
        vmin, vmax = np.percentile(scores, [2, 98])
        umap = adata.obsm["X_umap"]
        fig, ax = plt.subplots(figsize=(6, 5))
        sctr = ax.scatter(umap[:, 0], umap[:, 1], c=scores.values, cmap="viridis",
                           s=0.5, alpha=0.6, rasterized=True, vmin=vmin, vmax=vmax)
        plt.colorbar(sctr, ax=ax, label=args.score_name)
        ax.set(xlabel="UMAP1", ylabel="UMAP2", xticks=[], yticks=[], title=args.score_name)
        fig.tight_layout()
        fig.savefig(fig_dir / f"{args.score_name}_umap.png", dpi=200, bbox_inches="tight")
        plt.close(fig)

    for col in args.group_cols:
        g = adata.obs.groupby(col, observed=True)[args.score_name].agg(mean="mean", sd="std").reset_index().sort_values("mean", ascending=False)
        fig, ax = plt.subplots(figsize=(max(4, len(g) * 0.3), 4))
        x = np.arange(len(g))
        ax.bar(x, g["mean"], yerr=g["sd"], color="#4C78A8", error_kw=dict(capsize=2))
        ax.axhline(0, color="0.4", lw=0.6)
        ax.set_xticks(x)
        ax.set_xticklabels(g[col].astype(str), rotation=45, ha="right")
        ax.set_ylabel(f"mean {args.score_name}")
        ax.set_title(f"{args.score_name} by {col}")
        fig.tight_layout()
        fig.savefig(fig_dir / f"{args.score_name}_by_{col}.png", dpi=200, bbox_inches="tight")
        plt.close(fig)

    print(f"\nfigures -> {fig_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
