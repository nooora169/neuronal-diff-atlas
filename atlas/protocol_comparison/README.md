# Protocol comparison

`protocol_distance.py` measures, per stage bin, the distance between protocols
on a gene set: pseudobulk replicate units (output of
`pseudobulk/build_pseudobulk.py`) are log2 CPM transformed and z-scored per
gene, and the distance between two protocols is the Euclidean distance between
their unit means divided by the square root of the number of genes. Intervals
come from resampling units within protocol and bin, and the change from the
first to the last bin is compared with a null of random gene sets matched gene
by gene on mean-expression decile. `variance_partition.py` splits the variance
of a per-sample outcome (for example the logit fraction of on-target cells)
into crossed random intercepts such as line, pool, culture day and dataset
(REML, statsmodels MixedLM).

```bash
python protocol_distance.py --counts-npz pb/pseudobulk_counts.npz --groups-csv pb/pseudobulk_groups.csv \
    --protocol-col protocol --bin-col bin --bins Early Mid Late \
    --gene-set patterning=patterning.txt --gene-set maturation=maturation.txt --out-dir distances/
python variance_partition.py --table samples.csv --k-col n_on_target --n-col n_cells \
    --components line pool day dataset --by protocol --out variance_partition.csv
```

Running `protocol_distance.py` on a patterning set and a maturation set shows
whether protocols converge on one and stay apart on the other. Pseudobulks
include all cells of a bin, so convergence on maturation genes partly reflects
every protocol making neurons; a run on neurons only separates the two. In
`variance_partition.py`, components with a single level within a fit (for
example one donor) are dropped because they are not identifiable.
