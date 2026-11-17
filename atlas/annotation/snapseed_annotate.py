#!/usr/bin/env python3
"""
Cell-type annotation with Snapseed's hierarchical marker scoring (AUROC).
Clusters the object (normalize_total 1e4, log1p, 2,000 seurat HVGs, 30 PCs,
Leiden), scores each cluster against a marker-gene hierarchy (YAML: name ->
{marker_genes, subtypes}) and assigns each cluster the deepest hierarchy node
it resolves to. The atlas used Leiden resolution 1.1 (--resolution 1.1).

With --known-labels-col, cells that already carry a label are used only to
report agreement (they do not enter clustering or scoring), and level_1..level_3
are filled for the remaining cells from the ancestor chain of their Snapseed
call, so all cells have the same columns.

X must hold raw counts; the written object has log-normalised X.

Requires snapseed, not on PyPI:
    pip install "git+https://github.com/devsystemslab/snapseed.git"

    python snapseed_annotate.py --h5ad query.h5ad --marker-yaml markers/brain_markers.yaml \\
        --out query_annotated.h5ad
    python snapseed_annotate.py --h5ad query.h5ad --marker-yaml markers/brain_markers.yaml \\
        --known-labels-col cell_type --out query_annotated.h5ad
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path


def build_ancestor_chain(hierarchy):
    """name -> list of ancestor node names from the hierarchy root down to itself."""
    chain_map = {}

    def walk(name, node, path):
        this_path = path + [name]
        chain_map[name] = this_path
        for child_name, child in (node.get("subtypes") or {}).items():
            walk(child_name, child, this_path)

    for top_name, top_node in hierarchy.items():
        walk(top_name, top_node, [])
    return chain_map


def deepest_call(row, level_cols):
    for c in reversed(level_cols):
        v = row[c]
        if v is not None and str(v) not in ("nan", "None", ""):
            return v
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                  formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h5ad", required=True, type=Path)
    ap.add_argument("--marker-yaml", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--known-labels-col", default=None,
                     help="obs column with existing labels, used as a validation "
                          "check and to backfill hierarchy levels for the rest")
    ap.add_argument("--cluster-col", default="leiden",
                     help="obs column to write Leiden cluster ids to")
    ap.add_argument("--resolution", type=float, default=1.1)
    ap.add_argument("--n-hvg", type=int, default=2000)
    ap.add_argument("--n-pcs", type=int, default=30)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    import numpy as np
    import pandas as pd
    import scanpy as sc
    import anndata as ad
    import yaml

    try:
        import snapseed as snap
    except ImportError:
        sys.exit("snapseed not importable: "
                 "pip install \"git+https://github.com/devsystemslab/snapseed.git\"")

    np.random.seed(args.seed)

    adata = ad.read_h5ad(args.h5ad)
    print(f"{adata.n_obs:,} cells x {adata.n_vars:,} genes")

    with open(args.marker_yaml) as fh:
        hierarchy = yaml.safe_load(fh)
    hierarchy.pop("all_markers", None)
    ancestor_chain = build_ancestor_chain(hierarchy)

    all_markers = set()
    def collect(d):
        for v in d.values():
            all_markers.update(v.get("marker_genes", []))
            if "subtypes" in v:
                collect(v["subtypes"])
    collect(hierarchy)
    present = all_markers & set(adata.var_names)
    print(f"marker genes present: {len(present)}/{len(all_markers)}")
    if len(present) < len(all_markers) * 0.5:
        print("warning: fewer than half the marker genes are present; check the gene "
              "symbol convention", file=sys.stderr)

    print(f"clustering (Leiden, resolution {args.resolution})")
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=args.n_hvg, flavor="seurat")
    sc.pp.pca(adata, n_comps=args.n_pcs, random_state=args.seed, use_highly_variable=True)
    sc.pp.neighbors(adata, random_state=args.seed)
    sc.tl.leiden(adata, resolution=args.resolution, random_state=args.seed,
                 key_added=args.cluster_col)
    print(f"{adata.obs[args.cluster_col].nunique()} clusters")

    print("scoring clusters against the marker hierarchy (AUROC)")
    result = snap.annotate_hierarchy(adata, hierarchy, group_name=args.cluster_col,
                                      method="auroc")
    assignments = result["assignments"]

    # annotate_hierarchy emits one column per depth, NaN past the depth a
    # cluster resolved to; sort numerically and take the deepest
    level_cols = sorted([c for c in assignments.columns if str(c).startswith("level_")],
                         key=lambda c: int(str(c).split("_")[-1])) or list(assignments.columns)
    cluster_to_label = {idx: deepest_call(row, level_cols) for idx, row in assignments.iterrows()}
    adata.obs["cell_type_snapseed"] = adata.obs[args.cluster_col].map(cluster_to_label)

    ck = args.known_labels_col
    if ck:
        if ck not in adata.obs.columns:
            sys.exit(f"--known-labels-col {ck!r} not in obs")
        known_label = adata.obs[ck].astype(object)
        is_known = known_label.notna() & ~known_label.astype(str).isin({"", "nan", "None", "NA"})
        adata.obs["cell_type_final"] = np.where(
            is_known, known_label, adata.obs["cell_type_snapseed"])
        adata.obs["cell_type_source"] = np.where(is_known, "known", "snapseed")

        val = adata.obs.loc[is_known].copy()
        val["agree"] = val["cell_type_snapseed"].astype(str) == val[ck].astype(str)
        print(f"\nvalidation on {len(val):,} cells with a known label: "
              f"{val['agree'].mean() * 100:.1f}% agreement")

        LEVEL_COLS = [f"level_{i}" for i in range(1, 4)]
        for col in LEVEL_COLS:
            adata.obs[col] = adata.obs[col].astype(object) if col in adata.obs else pd.NA
        for idx in adata.obs.index[~is_known]:
            chain = ancestor_chain.get(str(adata.obs.at[idx, "cell_type_snapseed"]))
            if not chain:
                continue
            for depth, col in enumerate(LEVEL_COLS):
                if depth < len(chain):
                    adata.obs.at[idx, col] = chain[depth]
        label_cols = ["cell_type_snapseed", "cell_type_final", "cell_type_source"] + LEVEL_COLS
    else:
        label_cols = ["cell_type_snapseed"]

    # object dtype mixing None with real strings fails the h5ad writer
    for col in label_cols:
        if col in adata.obs.columns:
            adata.obs[col] = pd.Categorical(adata.obs[col].astype(object))

    args.out.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(args.out, compression="gzip")
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
