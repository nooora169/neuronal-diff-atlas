#!/usr/bin/env python3
"""
Diffusion pseudotime for one lineage, filtered out of a larger multi-lineage
object, plus a tradeSeq-ready export (HVG counts + cell metadata).

Filter cascade (each step optional; cell counts are written per step so the
effect of each filter can be checked):
  1. --lineage-col/--lineage-labels   keep these labels
  2. --batch-col/--include-batches    restrict to these batches
  3. --exclude-cell-type-col/--exclude-cell-types   drop cells of another lineage
  4. --exclude-col/--exclude-values   a further single-column exclusion

Root rules
  gene-argmax   cell with the highest count of --root-gene (default TOP2A); a
                single-cell pick, sensitive to ties
  dc1-extreme   among --root-label cells at the earliest --day-col value, the
                cell most extreme on DC1 in the direction that puts --root-label
                before --terminal-label

With --lineage-order (labels in expected order) the Spearman correlation of
each diffusion component and of pseudotime with that order and with --day-col
is written to diffusion_components.csv. Use it to compare embeddings: an
integration latent can order cells by culture day instead of lineage.

    python lineage_dpt.py --h5ad atlas.h5ad --embedding-key X_pca \\
        --lineage-col celltype --lineage-labels P_FPP FPP NB DA \\
        --root-rule dc1-extreme --root-label P_FPP --terminal-label DA --day-col day \\
        --lineage-order P_FPP FPP NB DA --n-pcs 15 --out-dir midbrain_lineage/
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                  formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h5ad", required=True, type=Path,
                     help="raw counts + the embedding to run DPT on, already in one object")
    ap.add_argument("--embedding-key", required=True,
                     help="obsm key for neighbors/diffmap")
    ap.add_argument("--lineage-col", required=True)
    ap.add_argument("--lineage-labels", nargs="+", required=True)
    ap.add_argument("--batch-col", default="batch")
    ap.add_argument("--include-batches", nargs="+", default=None,
                     help="restrict to these batch values; omit to skip this filter")
    ap.add_argument("--exclude-cell-type-col", default=None)
    ap.add_argument("--exclude-cell-types", nargs="+", default=None)
    ap.add_argument("--exclude-col", default=None,
                     help="a further single-column exclusion, applied last")
    ap.add_argument("--exclude-values", nargs="+", default=None)
    ap.add_argument("--root-rule", choices=["gene-argmax", "dc1-extreme"], default="gene-argmax")
    ap.add_argument("--root-gene", default="TOP2A")
    ap.add_argument("--root-label", default=None, help="dc1-extreme: progenitor label (in --lineage-col)")
    ap.add_argument("--terminal-label", default=None, help="dc1-extreme: terminal label")
    ap.add_argument("--day-col", default=None, help="culture day column (root restriction and checks)")
    ap.add_argument("--lineage-order", nargs="+", default=None, help="labels in expected order, for checks")
    ap.add_argument("--n-bins", type=int, default=0, help="equal-occupancy pseudotime bins (0 = none)")
    ap.add_argument("--n-neighbors", type=int, default=50)
    ap.add_argument("--n-pcs", type=int, default=10)
    ap.add_argument("--n-top-genes", type=int, default=3000,
                     help="HVGs (seurat_v3) selected on the filtered set, for the tradeSeq export")
    ap.add_argument("--max-export-cells", type=int, default=30_000,
                     help="uniform random cap on cells written to the tradeSeq export "
                          "(the R scripts subsample further by label)")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out-dir", required=True, type=Path)
    args = ap.parse_args()

    import numpy as np
    import pandas as pd
    import scanpy as sc
    import anndata as ad

    args.out_dir.mkdir(parents=True, exist_ok=True)

    adata = ad.read_h5ad(args.h5ad)
    print(f"{adata.n_obs:,} cells x {adata.n_vars:,} genes")
    if args.embedding_key not in adata.obsm:
        sys.exit(f"obsm has no {args.embedding_key!r}. Available: {list(adata.obsm.keys())}")
    if args.root_rule == "gene-argmax" and args.root_gene not in adata.var_names:
        sys.exit(f"{args.root_gene!r} not in var_names")
    if args.root_rule == "dc1-extreme" and not (args.root_label and args.terminal_label and args.day_col):
        ap.error("dc1-extreme needs --root-label, --terminal-label and --day-col")

    cascade = [("0. input", adata.n_obs)]
    mask = adata.obs[args.lineage_col].isin(args.lineage_labels).to_numpy()
    cascade.append((f"1. {args.lineage_col} in {args.lineage_labels}", int(mask.sum())))

    if args.include_batches:
        mask &= adata.obs[args.batch_col].isin(args.include_batches).to_numpy()
        cascade.append((f"2. {args.batch_col} in {args.include_batches}", int(mask.sum())))
    if args.exclude_cell_types:
        mask &= ~adata.obs[args.exclude_cell_type_col].isin(args.exclude_cell_types).to_numpy()
        cascade.append((f"3. drop {args.exclude_cell_type_col} in {args.exclude_cell_types}", int(mask.sum())))
    if args.exclude_values:
        mask &= ~adata.obs[args.exclude_col].isin(args.exclude_values).to_numpy()
        cascade.append((f"4. drop {args.exclude_col} in {args.exclude_values}", int(mask.sum())))

    cascade_df = pd.DataFrame(cascade, columns=["step", "n_cells"])
    cascade_df["pct_of_step0"] = (100 * cascade_df.n_cells / cascade_df.n_cells.iloc[0]).round(2)
    cascade_df.to_csv(args.out_dir / "filter_cascade.csv", index=False)
    print(cascade_df.to_string(index=False))

    sub = adata[mask].copy()
    if args.batch_col in sub.obs:
        print(f"\nper-batch composition:\n{sub.obs[args.batch_col].value_counts().to_string()}")

    sc.pp.neighbors(sub, use_rep=args.embedding_key, n_neighbors=args.n_neighbors,
                     n_pcs=args.n_pcs, random_state=args.seed)
    sc.tl.diffmap(sub)

    lab = sub.obs[args.lineage_col].astype(str).to_numpy()
    if args.root_rule == "gene-argmax":
        gi = sub.var_names.get_loc(args.root_gene)
        expr = np.asarray(sub.X[:, gi].todense()).ravel() if hasattr(sub.X, "todense") else np.asarray(sub.X[:, gi]).ravel()
        root_pos = int(np.argmax(expr))
        n_tied = int((expr == expr.max()).sum())
        print(f"\nroot = {sub.obs_names[root_pos]}  {args.root_gene}={expr[root_pos]:.0f}  ({n_tied} cells tied at max)")
        if n_tied > 1:
            print("warning: argmax root is not unique", file=sys.stderr)
    else:
        dc1 = sub.obsm["X_diffmap"][:, 1]
        day = pd.to_numeric(sub.obs[args.day_col], errors="coerce").to_numpy()
        prog, term = lab == args.root_label, lab == args.terminal_label
        sign = 1 if np.median(dc1[term]) > np.median(dc1[prog]) else -1
        cand = np.flatnonzero(prog & (day == np.nanmin(day[prog])))
        root_pos = int(cand[np.argmin(sign * dc1[cand])])
        print(f"\nroot = {sub.obs_names[root_pos]}  {args.root_label}, day {day[root_pos]:g}")
    sub.uns["iroot"] = root_pos
    sc.tl.dpt(sub)

    if args.lineage_order:
        from scipy.stats import spearmanr
        rank = pd.Series(lab).map({c: i for i, c in enumerate(args.lineage_order)}).to_numpy(float)
        ok = ~np.isnan(rank)
        day = pd.to_numeric(sub.obs[args.day_col], errors="coerce").to_numpy() if args.day_col else None
        D = sub.obsm["X_diffmap"]
        rows = []
        for name, v in [(f"DC{j}", D[:, j]) for j in range(1, min(6, D.shape[1]))] + \
                       [("dpt_pseudotime", sub.obs["dpt_pseudotime"].to_numpy(float))]:
            r = {"component": name, "rho_lineage": spearmanr(v[ok], rank[ok])[0]}
            if day is not None:
                r["rho_day"] = spearmanr(v, day, nan_policy="omit")[0]
            rows.append(r)
        dc = pd.DataFrame(rows).round(4)
        dc.to_csv(args.out_dir / "diffusion_components.csv", index=False)
        print(dc.to_string(index=False))

    if args.n_bins:
        sub.obs["pt_bin"] = pd.qcut(sub.obs["dpt_pseudotime"].astype(float), args.n_bins, labels=False, duplicates="drop")

    pt = sub.obs.copy()
    pt["dpt_pseudotime"] = sub.obs["dpt_pseudotime"].astype(float)
    pt.reset_index().to_csv(args.out_dir / "filtered_pseudotime.csv", index=False)

    sc.pp.highly_variable_genes(sub, n_top_genes=args.n_top_genes, flavor="seurat_v3")
    hv = sub.var["highly_variable"].to_numpy()
    rng = np.random.default_rng(args.seed)
    keep = np.arange(sub.n_obs)
    if sub.n_obs > args.max_export_cells:
        keep = np.sort(rng.choice(sub.n_obs, args.max_export_cells, replace=False))
    print(f"\ntradeSeq export: {len(keep):,} cells x {int(hv.sum())} HVGs")

    export_counts = sub.X[keep][:, hv]
    export_counts = export_counts.todense() if hasattr(export_counts, "todense") else export_counts
    pd.DataFrame(np.asarray(export_counts).T.astype(int),
                 index=sub.var_names[hv], columns=sub.obs_names[keep]
                 ).to_csv(args.out_dir / "tradeseq_counts.csv")
    sub.obs.iloc[keep].assign(pseudotime=sub.obs["dpt_pseudotime"].to_numpy()[keep]
                               ).to_csv(args.out_dir / "tradeseq_cellmeta.csv")

    print(f"\nwrote {args.out_dir}/")
    return 0


if __name__ == "__main__":
    sys.exit(main())
