#!/usr/bin/env python3
"""
scDRS scoring with control gene sets matched on gene length and a batch
covariate, then group analysis, for every trait in a .gs file.

Why: MAGMA top-1,000 gene sets are enriched for long genes, and scDRS matches
control genes on mean and variance only. Datasets differ in long-gene capture
(e.g. intronic reads counted or not), so uncorrected scores can follow the
dataset mix of a group rather than the trait. Check with a negative-control
trait (e.g. height).

Modes
  default   scDRS defaults: 20 x 20 mean-variance strata, no extra covariate
  dataset   + one-hot batch covariate (first level dropped)
  length    controls matched on mean x var x gene-length quartile (10 x 10 x 4)
  both      dataset + length
  fine      batch covariate + controls matched on mean x var (7 x 7) x 6 log-length
            bins (<20, 20-50, 50-100, 100-250, 250-500, >500 kb). Quartiles are too
            coarse: trait genes are over-represented above 500 kb.
  fine_cov  fine + per-cell covariate log(fraction of counts in genes >500 kb).
            Also removes real long-gene expression in neurons; run next to fine.

Gene length = max span per symbol in a MAGMA-style gene.loc (Entrez chr start
end strand symbol). Use --batch-col none for single-batch panels, and never a
batch column that is nested with the biology being tested (e.g. sample when
every sample is one age or region).

    python score_matched_controls.py --h5ad scdrs_cortex2d.h5ad --cov scdrs_cortex2d.cov \\
        --gs magma10kb_top1000.gs --gene-loc NCBI37.3.gene.loc --mode fine \\
        --batch-col dataset --groups celltype,pt_bin --out-dir out/fine/cortex2d
"""
import argparse
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scdrs

LENGTH_BINS = [0, 2e4, 5e4, 1e5, 2.5e5, 5e5, np.inf]
LONG_GENE = 5e5


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h5ad", required=True, type=Path, help="raw counts (build_scoring_object.py)")
    ap.add_argument("--cov", required=True, type=Path, help="covariate tsv (const + log1p_n_genes)")
    ap.add_argument("--gs", required=True, type=Path)
    ap.add_argument("--gene-loc", type=Path, help="needed for length / both / fine / fine_cov")
    ap.add_argument("--mode", default="fine", choices=["default", "dataset", "length", "both", "fine", "fine_cov"])
    ap.add_argument("--groups", required=True, help="comma-separated obs columns for group analysis")
    ap.add_argument("--traits", default="all", help="comma-separated subset of the .gs traits")
    ap.add_argument("--batch-col", default="dataset", help="obs column for the batch covariate; 'none' to skip")
    ap.add_argument("--batch-file", type=Path, default=None,
                    help="optional csv: cell id (first column) -> --batch-col, when obs lacks it")
    ap.add_argument("--obs-file", type=Path, default=None,
                    help="optional csv: cell id (first column) -> extra group columns")
    ap.add_argument("--keep-file", type=Path, default=None,
                    help="optional csv: cell ids (first column) to score; other cells are dropped first")
    ap.add_argument("--n-ctrl", type=int, default=1000)
    ap.add_argument("--out-dir", required=True, type=Path)
    args = ap.parse_args()

    t0 = time.time()
    log = lambda m: print(f"[{time.time() - t0:7.0f} s] {m}", flush=True)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    groups = args.groups.split(",")
    use_len = args.mode in ("length", "both", "fine", "fine_cov")
    use_batch = args.mode in ("dataset", "both", "fine", "fine_cov") and args.batch_col != "none"
    if use_len and args.gene_loc is None:
        ap.error(f"--mode {args.mode} needs --gene-loc")

    adata = scdrs.util.load_h5ad(str(args.h5ad), flag_filter_data=False, flag_raw_count=True)
    log(f"{adata.n_obs:,} x {adata.n_vars:,}; mode {args.mode}")
    if args.batch_file:
        bf = pd.read_csv(args.batch_file, index_col=0)[args.batch_col].astype(str)
        assert adata.obs_names.isin(bf.index).all(), "batch file misses cells"
        adata.obs[args.batch_col] = bf.reindex(adata.obs_names).to_numpy()
    if args.obs_file:
        of = pd.read_csv(args.obs_file, index_col=0, dtype=str)
        assert adata.obs_names.isin(of.index).all(), "obs file misses cells"
        for k in of.columns:
            adata.obs[k] = of[k].reindex(adata.obs_names).to_numpy()
    if args.keep_file:
        keep = pd.read_csv(args.keep_file, index_col=0).index.astype(str)
        adata = adata[adata.obs_names.isin(keep)].copy()
        log(f"kept {adata.n_obs:,} cells listed in {args.keep_file.name}")
    missing = [g for g in groups if g not in adata.obs]
    if missing:
        raise SystemExit(f"group columns not in obs: {missing}")
    if use_batch and args.batch_col not in adata.obs:
        raise SystemExit(f"no obs column {args.batch_col!r}: give --batch-file, or --batch-col none")
    dict_gs = scdrs.util.load_gs(str(args.gs), src_species="human", dst_species="human",
                                 to_intersect=adata.var_names)
    traits = list(dict_gs) if args.traits == "all" else args.traits.split(",")
    unknown = [t for t in traits if t not in dict_gs]
    if unknown:
        raise SystemExit(f"not in {args.gs.name}: {unknown}")
    cov = pd.read_csv(args.cov, sep="\t", index_col=0).reindex(adata.obs_names)
    if use_batch:
        b = adata.obs[args.batch_col].astype(str)
        cov = pd.concat([cov, pd.get_dummies(b, prefix="batch", drop_first=True, dtype=float)], axis=1)
        log(f"batch covariate: {b.nunique()} levels")

    span = None
    if use_len:
        gl = pd.read_csv(args.gene_loc, sep=r"\s+", header=None,
                         names=["entrez", "chr", "start", "stop", "strand", "symbol"])
        span = (gl.stop - gl.start + 1).groupby(gl.symbol).max()
    if args.mode == "fine_cov":
        # after load_h5ad(flag_raw_count=True) X is log1p(CP10k)
        longg = np.flatnonzero(span.reindex(adata.var_names).fillna(0).to_numpy() > LONG_GENE)
        Xl = adata.X[:, longg]
        frac = np.asarray(Xl.expm1().sum(1) if hasattr(Xl, "expm1") else np.expm1(Xl).sum(1)).ravel() / 1e4
        cov["log_longgene_frac"] = np.log(frac + 1e-4)
        log(f"long-gene covariate over {len(longg)} genes")
    if cov.isna().any().any():
        raise SystemExit("covariate table has missing values for some cells")

    nb = {"default": 20, "dataset": 20, "length": 10, "both": 10, "fine": 7, "fine_cov": 7}[args.mode]
    scdrs.preprocess(adata, cov=cov, n_mean_bin=nb, n_var_bin=nb, copy=False)
    key = "mean_var"
    man = {"args": {k: str(v) for k, v in vars(args).items()}, "scdrs": scdrs.__version__,
           "cov_columns": list(cov.columns), "n_mean_var_bin": nb}
    if use_len:
        gs_stats = adata.uns["SCDRS_PARAM"]["GENE_STATS"]
        L = span.reindex(gs_stats.index)
        if args.mode in ("length", "both"):
            q = pd.qcut(L, 4, labels=False)
        else:
            q = pd.cut(L, LENGTH_BINS, labels=False)
        q = q.astype("Int64").astype(str).replace("<NA>", "NA")
        gs_stats["mean_var_len"] = gs_stats["mean_var"].astype(str) + "_L" + q.to_numpy()
        key = "mean_var_len"
        sizes = gs_stats[key].value_counts()
        man |= {"genes_with_length": int(L.notna().sum()), "n_strata": int(len(sizes)),
                "median_genes_per_stratum": float(sizes.median())}
        log(f"{len(sizes)} strata; {L.notna().sum():,}/{len(L):,} genes with a length")
        if len(sizes) >= len(gs_stats) / 10:
            # scDRS treats the key as categorical only below n_genes / 10 strata
            raise SystemExit(f"{len(sizes)} strata for {len(gs_stats)} genes: too many for scDRS matching")

    for t in traits:
        genes, w = dict_gs[t]
        if len(genes) < 10:
            log(f"{t}: skipped ({len(genes)} genes)")
            continue
        res = scdrs.score_cell(adata, genes, gene_weight=w, ctrl_match_key=key, n_ctrl=args.n_ctrl,
                               weight_opt="vs", return_ctrl_raw_score=False,
                               return_ctrl_norm_score=True, verbose=False)
        res.iloc[:, :6].to_csv(args.out_dir / f"{t}.score.gz", sep="\t", compression="gzip")
        grp = scdrs.method.downstream_group_analysis(adata=adata, df_full_score=res, group_cols=groups)
        for g in groups:
            grp[g].to_csv(args.out_dir / f"{t}.scdrs_group.{g}", sep="\t")
        log(f"{t}: {len(genes)} genes")
        del res, grp
    man["elapsed_s"] = round(time.time() - t0)
    # one manifest per trait list, so parallel per-trait jobs do not overwrite each other
    tag = "all" if args.traits == "all" else "_".join(traits)
    (args.out_dir / f"manifest_{args.mode}_{tag}.json").write_text(json.dumps(man, indent=2, default=str))


if __name__ == "__main__":
    main()
