#!/usr/bin/env python3
"""
Synthetic inputs for the smoke test: a raw-count h5ad, a cell table, a
MAGMA-style gene.loc with gene lengths across all six length bins, MAGMA
genes.out files for three traits, and two munged sumstats files.

    python make_synthetic.py --out-dir data/
"""
import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--n-cells", type=int, default=1500)
    ap.add_argument("--n-genes", type=int, default=4000)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)
    out = args.out_dir
    out.mkdir(parents=True, exist_ok=True)

    n, g = args.n_cells, args.n_genes
    genes = [f"GENE{i}" for i in range(g)]
    celltype = rng.choice(["progenitor", "neuron", "glia"], n)
    batch = rng.choice(["batchA", "batchB"], n)
    rate = rng.gamma(0.3, 2.0, g)
    lib = rng.lognormal(0, 0.3, n)[:, None]
    X = sp.csr_matrix(rng.poisson(rate[None, :] * lib).astype(np.float32))
    cells = [f"cell{i}" for i in range(n)]
    obs = pd.DataFrame({"celltype": celltype, "batch": batch,
                        "pseudotime": rng.uniform(0, 1, n)}, index=cells)
    ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes)).write_h5ad(out / "counts.h5ad")
    obs.assign(cell_id=cells)[["cell_id", "celltype", "batch"]].to_csv(out / "cells.csv.gz", index=False)

    span = np.exp(rng.uniform(np.log(5e3), np.log(1.5e6), g)).astype(int)
    start = rng.integers(1_000_000, 100_000_000, g)
    chrom = rng.integers(1, 23, g)
    loc = pd.DataFrame({"entrez": np.arange(1, g + 1), "chr": chrom, "start": start,
                        "stop": start + span, "strand": "+", "symbol": genes})
    loc.to_csv(out / "genes.gene.loc", sep="\t", header=False, index=False)

    for t in ["traitA", "traitB", "height"]:
        z = rng.normal(size=g) + (span > 2e5) * 0.5
        pd.DataFrame({"GENE": loc.entrez, "CHR": chrom, "START": start, "STOP": start + span,
                      "NSNPS": 10, "NPARAM": 5, "N": 100000, "ZSTAT": z,
                      "P": 0.5}).to_csv(out / f"{t}.genes.out", sep=" ", index=False)

    m = 120_000
    snp = [f"rs{i}" for i in range(m)]
    for t in ["traitA", "traitB"]:
        pd.DataFrame({"SNP": snp, "A1": "A", "A2": "G", "Z": rng.normal(size=m),
                      "N": 100000}).to_csv(out / f"{t}.sumstats.gz", sep="\t", index=False)
    print(f"wrote synthetic inputs to {out}")


if __name__ == "__main__":
    main()
