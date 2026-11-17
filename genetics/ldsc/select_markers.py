#!/usr/bin/env python3
"""
Marker gene lists for LDSC annotations: one list per group (cell type or
pseudotime bin), one gene symbol per line as make_annot.py expects, plus
markers.txt with every gene in the object as the background.

Per group: one-vs-rest Wilcoxon (scanpy), BH-adjusted P < --fdr, ranked by
log2 fold change, top --top-pct kept. Groups with fewer than --min-cells cells
are dropped first. The annotation is binary gene-set membership.

The background is every gene in the object, so it depends on the object's gene
space (for the atlas, the 7,000 integration HVGs). We used --min-cells 900 for
the large 2D objects and 100 for the smaller 3D and fetal subsets.

    # by cell type
    python select_markers.py --h5ad atlas.h5ad --group-col cell_type \\
        --min-cells 900 --top-pct 10 --out-dir markers/by_celltype

    # by pseudotime bin (equal-size bins; cells without pseudotime are left out)
    python select_markers.py --h5ad atlas.h5ad --pseudotime-col dpt_pseudotime \\
        --n-bins 20 --min-cells 900 --top-pct 30 --out-dir markers/by_pt_bin
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                  formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h5ad", required=True, type=Path)
    ap.add_argument("--group-col", default="pt_bin",
                     help="obs column to group by (a cell-type column, or the pseudotime-bin "
                          "column this script creates when --pseudotime-col is given)")
    ap.add_argument("--pseudotime-col", default=None,
                     help="if given, bin this numeric column into --n-bins via qcut and write "
                          "the result into --group-col, instead of using an existing column")
    ap.add_argument("--n-bins", type=int, default=20)
    ap.add_argument("--min-cells", type=int, default=900,
                     help="drop groups with fewer cells than this before testing")
    ap.add_argument("--top-pct", type=float, default=10,
                     help="keep the top X%% of significant genes per group, ranked by log2FC")
    ap.add_argument("--fdr", type=float, default=0.05)
    ap.add_argument("--out-dir", required=True, type=Path)
    args = ap.parse_args()

    import pandas as pd
    import scanpy as sc
    import anndata as ad

    args.out_dir.mkdir(parents=True, exist_ok=True)

    adata = ad.read_h5ad(args.h5ad)
    print(f"{adata.n_obs:,} cells x {adata.n_vars:,} genes")

    if args.pseudotime_col:
        if args.pseudotime_col not in adata.obs:
            sys.exit(f"obs has no column {args.pseudotime_col!r}")
        adata = adata[adata.obs[args.pseudotime_col].notna().to_numpy()].copy()
        b = pd.qcut(adata.obs[args.pseudotime_col], q=args.n_bins, labels=False, duplicates="drop")
        adata.obs[args.group_col] = "bin" + (b.astype(int) + 1).astype(str)
    elif args.group_col not in adata.obs:
        sys.exit(f"obs has no column {args.group_col!r} (and no --pseudotime-col given to build it)")

    adata.obs[args.group_col] = adata.obs[args.group_col].astype(str)
    counts = adata.obs[args.group_col].value_counts()
    valid_groups = counts[counts >= args.min_cells].index.tolist()
    dropped = counts[counts < args.min_cells]
    if len(dropped):
        print(f"dropping {len(dropped)} group(s) under {args.min_cells} cells: {dropped.to_dict()}")
    adata = adata[adata.obs[args.group_col].isin(valid_groups)].copy()
    print(f"{len(valid_groups)} groups retained: {sorted(valid_groups)}")

    for group in sorted(valid_groups):
        sc.tl.rank_genes_groups(adata, groupby=args.group_col, groups=[group],
                                 method="wilcoxon", use_raw=False, key_added="rank_genes_groups")
        markers = sc.get.rank_genes_groups_df(adata, group=group, key="rank_genes_groups")
        markers = markers[markers["pvals_adj"] < args.fdr].sort_values(
            "logfoldchanges", ascending=False)
        cutoff = max(1, int(len(markers) * args.top_pct / 100))
        top = markers.head(cutoff)

        safe_name = group.replace("/", "").replace("_", "")
        out_path = args.out_dir / f"{safe_name}.txt"
        top["names"].to_csv(out_path, index=False, header=False)
        print(f"  {group}: {len(markers):,} significant (FDR<{args.fdr}), "
              f"kept top {args.top_pct:.0f}% = {len(top):,} -> {out_path.name}")

    bg_path = args.out_dir / "markers.txt"
    bg_path.write_text("\n".join(adata.var_names) + "\n")
    print(f"\nwrote {len(valid_groups)} group marker files + background gene list "
          f"({adata.n_vars:,} genes) to {args.out_dir}/")
    return 0


if __name__ == "__main__":
    sys.exit(main())
