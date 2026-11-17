# QC

Checks to run on an `.h5ad` before analysis. Most read only `obs`/`var` and
matrix samples through `h5py`, so they finish in seconds on multi-GB files
without loading the matrix. `inspect_h5ad.py` reports where raw counts are (if
anywhere), the normalisation of each matrix (counts, CP10K, CPM, log1p,
scaled), the embeddings and graphs present, and obs columns whose missing values
are stored as strings such as `"nan"`. `profile_obs.py` prints full value counts
for every obs column. `summarize_inspections.py` collapses the JSON reports from
`inspect_h5ad.py --json-dir` into one markdown table. `recompress_h5ad.py`
rewrites a sparse `X` with gzip in chunks (the input file is not modified).
`preflight_qc.py` checks obs_names uniqueness, label and donor coverage per
batch, timepoint coverage per batch and null-like string categories before an
integration or training job.

```bash
python inspect_h5ad.py atlas.h5ad --json-dir reports/
python summarize_inspections.py reports/ > SUMMARY.md
python profile_obs.py atlas.h5ad --cross batch
python preflight_qc.py --h5ad atlas.h5ad --cell-type-col cell_type --batch-col batch
python recompress_h5ad.py atlas.h5ad atlas.gz.h5ad --float32
```

String categories such as `"nan"` are not caught by `.isna()` and are kept by
`.dropna()`; recode them before filtering on a label column. `--float32` in
`recompress_h5ad.py` is exact only for integer values below 2^24; check the
`--dry-run` output first.
