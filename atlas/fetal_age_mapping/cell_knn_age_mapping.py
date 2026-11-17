#!/usr/bin/env python3
"""
Cell-level fetal age mapping: each in vitro cell gets the median age of its k
nearest fetal reference cells, in a PCA space fitted on the reference only (no
integration, so query cells do not shape the reference axis).

Per cell: counts / total over all genes in the object x 1e4, log1p; restricted
to --genes; z-scored with the reference mean / sd (clipped at +-10); projected
on the reference PCA.

Summaries per display group (--display-cols): median and IQR of mapped age, and
a 95% interval for the median by two-stage bootstrap (samples, then cells
within sample). Calibration is leave-one-donor-out: PCA and neighbours are
rebuilt without the donor and its cells are mapped.

    python cell_knn_age_mapping.py --h5ad cells.h5ad \\
        --ref-query "dataset == 'fetal' and region == 'forebrain' and cls == 'NPC'" \\
        --ref-age-col age_days --ref-donor-col donor --query "label == 'cortical_NPC'" \\
        --sample-col sample --display-cols dataset label culture_day \\
        --genes fam/cortical_NPC/reference_genes.csv --out-dir fam_knn/cortical_NPC
"""
import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h5ad", required=True, type=Path, help="raw counts, reference and query cells")
    ap.add_argument("--ref-query", required=True)
    ap.add_argument("--ref-age-col", required=True)
    ap.add_argument("--ref-donor-col", required=True)
    ap.add_argument("--query", required=True)
    ap.add_argument("--sample-col", required=True)
    ap.add_argument("--display-cols", nargs="+", required=True)
    ap.add_argument("--genes", required=True, type=Path, help="one gene per line (header 'gene' allowed)")
    ap.add_argument("--k", type=int, default=20)
    ap.add_argument("--n-pcs", type=int, default=30)
    ap.add_argument("--min-ref-counts", type=int, default=200, help="drop reference cells with fewer counts")
    ap.add_argument("--min-donor-cells", type=int, default=50)
    ap.add_argument("--n-boot", type=int, default=500)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out-dir", required=True, type=Path)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(args.seed)

    a = ad.read_h5ad(args.h5ad, backed="r")
    obs = a.obs.copy()
    ref = obs.index.isin(obs.query(args.ref_query).index)
    qry = obs.index.isin(obs.query(args.query).index)
    keep = np.flatnonzero(ref | qry)
    X = a.X[keep]
    X = X.tocsr() if sp.issparse(X) else sp.csr_matrix(X)
    obs = obs.iloc[keep]
    ref, qry = ref[keep], qry[keep]
    tot = np.asarray(X.sum(1)).ravel()
    ref &= tot >= args.min_ref_counts
    wanted = [g for g in Path(args.genes).read_text().split() if g != "gene"]
    gi = a.var_names.get_indexer(wanted)
    gi = gi[gi >= 0]
    print(f"{int(ref.sum()):,} reference cells, {int(qry.sum()):,} query cells, {len(gi)} genes")

    def norm(idx):
        M = X[idx][:, gi].toarray().astype(np.float32)
        return np.log1p(M / np.maximum(tot[idx], 1)[:, None] * 1e4)

    age = pd.to_numeric(obs[args.ref_age_col], errors="coerce").to_numpy()

    def fit_map(fidx, qidx):
        Fm = norm(fidx)
        mu, sd = Fm.mean(0), Fm.std(0)
        sd[sd == 0] = 1
        Fz = np.clip((Fm - mu) / sd, -10, 10)
        pca = PCA(args.n_pcs, random_state=args.seed).fit(Fz)
        nn = NearestNeighbors(n_neighbors=args.k).fit(pca.transform(Fz))
        _, nb = nn.kneighbors(pca.transform(np.clip((norm(qidx) - mu) / sd, -10, 10)))
        return np.median(age[fidx][nb], axis=1)

    fidx, qidx = np.flatnonzero(ref), np.flatnonzero(qry)
    cells = obs.iloc[qidx][[args.sample_col] + args.display_cols].copy()
    cells["knn_age"] = fit_map(fidx, qidx)
    cells["display"] = cells[args.display_cols].astype(str).agg("|".join, axis=1)
    cells.to_csv(args.out_dir / "knn_cell_ages.csv.gz")

    def two_stage(df):
        samp = df[args.sample_col].astype(str).to_numpy()
        us = np.unique(samp)
        vals = [df.knn_age.to_numpy()[samp == s] for s in us]
        meds = np.empty(args.n_boot)
        for b in range(args.n_boot):
            pick = rng.integers(0, len(us), len(us))
            meds[b] = np.median(np.concatenate([vals[i][rng.integers(0, len(vals[i]), len(vals[i]))] for i in pick]))
        return np.percentile(meds, [2.5, 97.5])

    rows = []
    for d, df in cells.groupby("display"):
        lo, hi = two_stage(df)
        rows.append({"display": d, "n_cells": len(df), "n_samples": df[args.sample_col].nunique(),
                     "knn_median": df.knn_age.median(), "knn_q25": df.knn_age.quantile(.25),
                     "knn_q75": df.knn_age.quantile(.75), "knn_median_lo": lo, "knn_median_hi": hi})
    summ = pd.DataFrame(rows).round(2)
    summ.to_csv(args.out_dir / "display_unit_knn.csv", index=False)
    print(summ.to_string(index=False))
    (cells.groupby(args.sample_col).knn_age.agg(["size", "median"]).rename(columns={"size": "n_cells"})
     .to_csv(args.out_dir / "sample_knn.csv"))

    donors = obs[args.ref_donor_col].astype(str).to_numpy()[fidx]
    cal = []
    for d in np.unique(donors):
        hold = fidx[donors == d]
        if len(hold) < args.min_donor_cells:
            continue
        m = fit_map(fidx[donors != d], hold)
        cal.append({"donor": d, "true_age": float(np.median(age[hold])), "donor_median": float(np.median(m)),
                    "mae_per_cell": float(np.mean(np.abs(m - age[hold]))), "n_cells": len(hold)})
    cal = pd.DataFrame(cal)
    if len(cal):
        cal["err"] = cal.donor_median - cal.true_age
        cal.to_csv(args.out_dir / "calibration_lodo_knn.csv", index=False)
        print(f"LODO: MAE {cal.err.abs().mean():.1f}, bias {cal.err.mean():+.1f}, "
              f"Spearman {cal[['true_age', 'donor_median']].corr('spearman').iloc[0, 1]:.2f} ({len(cal)} donors)")


if __name__ == "__main__":
    main()
