# Utils

General h5ad tools that read only `var` or `obs` through `h5py`.
`gene_intersection.py` maps each object to gene symbols (through its own var
symbol column when the index is Ensembl IDs), prints pairwise overlap and the
running intersection in the order given, and optionally writes the final gene
list. `export_obs_columns.py` writes selected obs columns to a gzipped CSV
without loading the matrix.

```bash
python gene_intersection.py fetal=fetal.h5ad organoid=organoid.h5ad --out genes.txt
python export_obs_columns.py --h5ad atlas.h5ad --columns cell_type batch donor --out meta.csv.gz
```

Objects can mix Ensembl IDs and symbols. An Ensembl-indexed object without a
recognised symbol column (`feature_name`, `gene_symbols`, `gene_name` and
similar) is reported and will share no genes with symbol-keyed objects.
