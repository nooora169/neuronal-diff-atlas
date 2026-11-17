#!/usr/bin/env python3
"""
scVI/scANVI reference-query integration with batch-corrected expression.

Stages: scVI on the reference batch, scVI query mapping, scANVI on the
reference, scANVI query mapping with label prediction. Query labels are held
out before scANVI training, so the reported agreement and confusion matrix are
a held-out label-transfer check. The corrected layer
(layers["X_scanvi_corrected"]) comes from get_normalized_expression with
transform_batch set to the reference, computed in chunks of cells; genes outside
--correct-genes are NaN.

    python scvi_scanvi_correction.py --in atlas.h5ad --out atlas_corrected.h5ad \\
        --model-dir models/ --ref-batch fetal
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

UNLABELLED = "Unknown"


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                  formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in", dest="in_path", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--model-dir", required=True, type=Path)
    ap.add_argument("--ref-batch", default="fetal")
    ap.add_argument("--batch-key", default="batch")
    ap.add_argument("--label-key", default="cell_type")
    ap.add_argument("--extra-covariate", default="sample_id",
                     help="categorical_covariate_key alongside --batch-key; '' to disable")
    ap.add_argument("--n-latent", type=int, default=30)
    ap.add_argument("--batch-size", type=int, default=1024)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--max-epochs-scvi-ref", type=int, default=None)
    ap.add_argument("--max-epochs-scvi-query", type=int, default=None)
    ap.add_argument("--max-epochs-scanvi-ref", type=int, default=None)
    ap.add_argument("--max-epochs-scanvi-query", type=int, default=None)
    ap.add_argument("--early-stopping-patience", type=int, default=10)
    ap.add_argument("--correct-genes", choices=["hvg", "all", "none"], default="hvg",
                     help="gene set for the corrected-expression layer; the model "
                          "itself always trains on every gene in --in")
    ap.add_argument("--n-hvg", type=int, default=2000)
    ap.add_argument("--chunk-size", type=int, default=200_000)
    ap.add_argument("--accelerator", default="cpu", choices=["cpu", "gpu"])
    args = ap.parse_args()

    import warnings
    warnings.filterwarnings("ignore")
    import numpy as np
    import pandas as pd
    import scanpy as sc
    import anndata as ad
    import scvi
    import torch
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    scvi.settings.seed = args.seed
    torch.manual_seed(args.seed)
    torch.set_float32_matmul_precision("high")
    args.model_dir.mkdir(parents=True, exist_ok=True)

    adata = sc.read_h5ad(args.in_path)
    print(f"{adata.n_obs:,} cells x {adata.n_vars:,} genes")

    for col in (args.batch_key, args.label_key):
        if col not in adata.obs:
            sys.exit(f"--in has no obs[{col!r}]")
    if args.ref_batch not in set(adata.obs[args.batch_key].astype(str)):
        sys.exit(f"--ref-batch {args.ref_batch!r} not in obs[{args.batch_key!r}]: "
                  f"{sorted(set(adata.obs[args.batch_key].astype(str)))}")

    cov_keys = [args.extra_covariate] if args.extra_covariate else []
    for c in cov_keys:
        if c not in adata.obs:
            sys.exit(f"--extra-covariate {c!r} not in obs")

    # unify missing labels before the split, so ref training never sees NaN and
    # scANVI's unlabeled_category matches cells that were never annotated
    lbl = adata.obs[args.label_key].astype(str)
    lbl = lbl.where(lbl.notna() & (lbl.str.lower() != "nan"), UNLABELLED)
    adata.obs[args.label_key] = pd.Categorical(lbl)

    is_ref = adata.obs[args.batch_key].astype(str) == args.ref_batch
    ref = adata[is_ref].copy()
    query = adata[~is_ref].copy()
    print(f"reference ({args.ref_batch}): {ref.n_obs:,} cells | query: {query.n_obs:,} cells")

    # keep the query's true label for a post-hoc check, then blank it so scANVI
    # never trains on it
    query.obs["_true_label"] = query.obs[args.label_key].copy()
    query.obs[args.label_key] = UNLABELLED

    def n_epochs_used(model) -> int:
        try:
            return int(len(next(iter(model.history.values()))))
        except Exception:
            return -1

    print("=== scVI: reference ===")
    scvi.model.SCVI.setup_anndata(ref, batch_key=args.batch_key,
                                   categorical_covariate_keys=cov_keys or None)
    scvi_ref = scvi.model.SCVI(ref, n_latent=args.n_latent, use_layer_norm="both",
                                use_batch_norm="none", encode_covariates=True,
                                dropout_rate=0.2, n_layers=2)
    scvi_ref.train(max_epochs=args.max_epochs_scvi_ref, accelerator=args.accelerator,
                    batch_size=args.batch_size, early_stopping=True,
                    early_stopping_patience=args.early_stopping_patience)
    print(f"  {n_epochs_used(scvi_ref)} epochs")
    ref.obsm["X_scVI"] = scvi_ref.get_latent_representation()
    scvi_ref_path = args.model_dir / "scvi_ref"
    scvi_ref.save(str(scvi_ref_path), overwrite=True)

    print("=== scVI: query mapping ===")
    scvi.model.SCVI.prepare_query_anndata(query, str(scvi_ref_path))
    scvi_query = scvi.model.SCVI.load_query_data(query, str(scvi_ref_path))
    scvi_query.train(max_epochs=args.max_epochs_scvi_query, accelerator=args.accelerator,
                      batch_size=args.batch_size, plan_kwargs={"weight_decay": 0.0},
                      early_stopping=True, early_stopping_patience=args.early_stopping_patience)
    print(f"  {n_epochs_used(scvi_query)} epochs")
    query.obsm["X_scVI"] = scvi_query.get_latent_representation()
    scvi_query_path = args.model_dir / "scvi_query"
    scvi_query.save(str(scvi_query_path), overwrite=True)

    print(f"=== scANVI: reference, labels={args.label_key} ===")
    scanvi_ref = scvi.model.SCANVI.from_scvi_model(
        scvi_ref, unlabeled_category=UNLABELLED, labels_key=args.label_key)
    scanvi_ref.train(max_epochs=args.max_epochs_scanvi_ref, accelerator=args.accelerator,
                      batch_size=args.batch_size, n_samples_per_label=100,
                      early_stopping=True, early_stopping_patience=args.early_stopping_patience)
    print(f"  {n_epochs_used(scanvi_ref)} epochs")
    ref.obsm["X_scANVI"] = scanvi_ref.get_latent_representation()
    scanvi_ref_path = args.model_dir / "scanvi_ref"
    scanvi_ref.save(str(scanvi_ref_path), overwrite=True)

    print("=== scANVI: query mapping + label prediction ===")
    scvi.model.SCANVI.prepare_query_anndata(query, str(scanvi_ref_path))
    scanvi_query = scvi.model.SCANVI.load_query_data(query, str(scanvi_ref_path))
    scanvi_query.train(max_epochs=args.max_epochs_scanvi_query, accelerator=args.accelerator,
                        batch_size=args.batch_size, plan_kwargs={"weight_decay": 0.0},
                        check_val_every_n_epoch=10, early_stopping=True,
                        early_stopping_patience=args.early_stopping_patience)
    print(f"  {n_epochs_used(scanvi_query)} epochs")
    query.obsm["X_scANVI"] = scanvi_query.get_latent_representation()
    pred_col = f"scanvi_pred_{args.label_key}"
    query.obs[pred_col] = scanvi_query.predict()
    scanvi_query.save(str(args.model_dir / "scanvi_query"), overwrite=True)

    known = query.obs["_true_label"].astype(str) != UNLABELLED
    acc = None
    if known.sum():
        acc = float((query.obs.loc[known, pred_col].astype(str)
                     == query.obs.loc[known, "_true_label"].astype(str)).mean())
        print(f"  label-transfer agreement on {int(known.sum()):,}/{query.n_obs:,} "
              f"query cells with a known label: {acc * 100:.1f}%")

        conf = (query.obs.loc[known].groupby(["_true_label", pred_col], observed=True)
                .size().unstack(fill_value=0))
        conf_norm = conf.div(conf.sum(axis=0), axis=1).fillna(0.0)
        fig, ax = plt.subplots(figsize=(max(8, conf.shape[1] * 0.4), max(8, conf.shape[0] * 0.4)))
        mesh = ax.pcolormesh(conf_norm.values, cmap="viridis")
        ax.set_xticks(np.arange(0.5, conf_norm.shape[1])); ax.set_xticklabels(conf_norm.columns, rotation=90, fontsize=6)
        ax.set_yticks(np.arange(0.5, conf_norm.shape[0])); ax.set_yticklabels(conf_norm.index, fontsize=6)
        ax.set_xlabel("scANVI predicted"); ax.set_ylabel(f"true {args.label_key}")
        ax.set_title(f"label transfer, {args.ref_batch} as reference ({acc * 100:.1f}% agreement)")
        fig.colorbar(mesh, ax=ax, label="fraction of predicted column")
        fig.tight_layout()
        fig_path = args.out.parent / f"{args.out.stem}_scanvi_confusion.png"
        fig.savefig(fig_path, dpi=200)
        plt.close(fig)
        conf_norm.to_csv(args.out.parent / f"{args.out.stem}_scanvi_confusion.csv")
    query.obs = query.obs.drop(columns=["_true_label"], errors="ignore")

    print(f"=== corrected expression (transform_batch={args.ref_batch!r}) ===")
    if args.correct_genes == "none":
        gene_list = None
    elif args.correct_genes == "hvg":
        hvg_tmp = adata.copy()
        sc.pp.highly_variable_genes(hvg_tmp, n_top_genes=args.n_hvg, flavor="seurat_v3")
        gene_list = list(hvg_tmp.var_names[hvg_tmp.var["highly_variable"]])
        del hvg_tmp
    else:
        gene_list = list(adata.var_names)
    if gene_list is not None:
        print(f"  {len(gene_list):,} genes")

    def corrected_chunked(model, sub):
        n = sub.n_obs
        out_arr = np.zeros((n, len(gene_list)), dtype=np.float32)
        for start in range(0, n, args.chunk_size):
            end = min(start + args.chunk_size, n)
            out_arr[start:end, :] = model.get_normalized_expression(
                adata=sub[start:end], transform_batch=args.ref_batch, gene_list=gene_list,
                library_size=1e4, return_numpy=True).astype(np.float32)
        return out_arr

    if gene_list is not None:
        ref_corr = corrected_chunked(scanvi_ref, ref)
        query_corr = corrected_chunked(scanvi_query, query)

    ref.obs[pred_col] = ref.obs[args.label_key]
    out = ad.concat({"ref": ref, "query": query}, join="outer", index_unique=None)
    dup = out.obs_names.duplicated().sum()
    if dup:
        print(f"warning: {dup} duplicate obs_names after reassembly", file=sys.stderr)

    if gene_list is not None:
        layer = np.zeros((out.n_obs, len(gene_list)), dtype=np.float32)
        layer[out.obs_names.get_indexer(ref.obs_names), :] = ref_corr
        layer[out.obs_names.get_indexer(query.obs_names), :] = query_corr
        full = np.full((out.n_obs, out.n_vars), np.nan, dtype=np.float32)
        full[:, out.var_names.get_indexer(gene_list)] = layer
        out.layers["X_scanvi_corrected"] = full
        out.uns["X_scanvi_corrected_genes"] = gene_list

    for col in out.obs.columns:
        if out.obs[col].dtype == object:
            out.obs[col] = pd.Categorical(out.obs[col].astype(str))

    out.uns["scvi_scanvi_provenance"] = {
        "in": str(args.in_path), "ref_batch": args.ref_batch, "batch_key": args.batch_key,
        "label_key": args.label_key, "extra_covariate": args.extra_covariate,
        "n_latent": args.n_latent, "seed": args.seed, "correct_genes_mode": args.correct_genes,
        "n_correct_genes": 0 if gene_list is None else len(gene_list),
        "label_transfer_agreement": acc, "model_dir": str(args.model_dir),
        "epochs": {"scvi_ref": n_epochs_used(scvi_ref), "scvi_query": n_epochs_used(scvi_query),
                   "scanvi_ref": n_epochs_used(scanvi_ref), "scanvi_query": n_epochs_used(scanvi_query)},
    }

    args.out.parent.mkdir(parents=True, exist_ok=True)
    out.write_h5ad(args.out, compression="gzip")
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
