#!/usr/bin/env python3
"""
Train one scPoli model on the whole object (no reference/query split) and write
the latent as obsm["X_scpoli"], with neighbors, Leiden and UMAP computed on it.
Only the latent is used; no label prediction.

    python scpoli_integration.py --h5ad atlas.h5ad --out-dir results/ \
        --condition-keys batch --cell-type-keys level_1 level_2 level_3

Outputs in --out-dir: scpoli_model/, integrated.h5ad, integrated_with_umap.h5ad,
params.json.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

EARLY_STOPPING = {
    "early_stopping_metric": "val_prototype_loss",
    "mode": "min",
    "threshold": 0,
    "patience": 20,
    "reduce_lr": True,
    "lr_patience": 13,
    "lr_factor": 0.1,
}


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                  formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h5ad", required=True, type=Path)
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--condition-keys", nargs="+", default=["batch"])
    ap.add_argument("--cell-type-keys", nargs="+", default=["cell_type"])
    ap.add_argument("--unknown-ct-names", nargs="+", default=["nan"],
                     help="obs values treated as missing labels")
    ap.add_argument("--embedding-dims", type=int, default=5)
    ap.add_argument("--epochs", type=int, default=7)
    ap.add_argument("--pretraining-epochs", type=int, default=5)
    ap.add_argument("--eta", type=float, default=10)
    ap.add_argument("--alpha-epoch-anneal", type=float, default=100)
    ap.add_argument("--unlabeled-prototype-training", action="store_true", default=False)
    ap.add_argument("--accelerator", default="cpu", choices=["cpu", "gpu"])
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    import numpy as np
    import scanpy as sc
    import anndata as ad
    import torch
    from scarches.models.scpoli import scPoli

    np.random.seed(args.seed)
    torch.manual_seed(args.seed)
    args.out_dir.mkdir(parents=True, exist_ok=True)

    print(f"torch {torch.__version__} | cuda available: {torch.cuda.is_available()}")
    if args.accelerator == "gpu" and not torch.cuda.is_available():
        sys.exit("GPU requested but torch reports no CUDA available.")

    adata = sc.read_h5ad(args.h5ad)
    print(f"{adata.n_obs:,} cells x {adata.n_vars:,} genes")

    for k in args.condition_keys + args.cell_type_keys:
        if k not in adata.obs:
            sys.exit(f"obs has no column '{k}'. Available: {', '.join(sorted(adata.obs.columns))}")

    for k in args.condition_keys + args.cell_type_keys:
        adata.obs[k] = adata.obs[k].astype(str)

    model = scPoli(adata=adata, condition_keys=args.condition_keys,
                    cell_type_keys=args.cell_type_keys,
                    unknown_ct_names=args.unknown_ct_names,
                    embedding_dims=args.embedding_dims)
    model.train(unlabeled_prototype_training=args.unlabeled_prototype_training,
                n_epochs=args.epochs, pretraining_epochs=args.pretraining_epochs,
                early_stopping_kwargs=EARLY_STOPPING, eta=args.eta,
                alpha_epoch_anneal=args.alpha_epoch_anneal)
    model.save(str(args.out_dir / "scpoli_model"), overwrite=True)

    adata.obsm["X_scpoli"] = model.get_latent(adata, mean=True)
    adata.write_h5ad(args.out_dir / "integrated.h5ad", compression="gzip")

    sc.pp.neighbors(adata, use_rep="X_scpoli", random_state=args.seed)
    sc.tl.leiden(adata, random_state=args.seed)
    sc.tl.umap(adata, random_state=args.seed)
    adata.write_h5ad(args.out_dir / "integrated_with_umap.h5ad", compression="gzip")

    (args.out_dir / "params.json").write_text(json.dumps({
        "input": str(args.h5ad), "condition_keys": args.condition_keys,
        "cell_type_keys": args.cell_type_keys, "unknown_ct_names": args.unknown_ct_names,
        "embedding_dims": args.embedding_dims, "epochs": args.epochs,
        "pretraining_epochs": args.pretraining_epochs, "eta": args.eta,
        "alpha_epoch_anneal": args.alpha_epoch_anneal, "seed": args.seed,
        "n_cells": int(adata.n_obs),
    }, indent=2))
    print(f"wrote {args.out_dir}/")
    return 0


if __name__ == "__main__":
    sys.exit(main())
