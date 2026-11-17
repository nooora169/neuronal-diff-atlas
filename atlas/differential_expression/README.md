# Differential expression

`de_nested_block.R` tests pseudobulk differential expression between two
conditions. Genes are filtered with `filterByExpr` and TMM-normalised, then
fitted with edgeR quasi-likelihood (`~ condition`, optionally with scaled
log10 sequencing depth as a covariate). A cluster column (for example source
or donor) that is nested within condition cannot enter as a fixed term, so a
third model uses voom and limma with the cluster as a `duplicateCorrelation`
block. The script records whether `~ condition + cluster` is rank-deficient on
the given design and refits the baseline model leaving out each cluster of the
non-reference condition in turn.

`go_enrichment.R` tests the genes passing FDR < 0.01 and |logFC| >= 1 for
over-representation of GO biological processes (clusterProfiler `enrichGO`,
org.Hs.eg.db, Benjamini-Hochberg), with genes of positive and negative logFC
tested separately and every gene in the DE table (the genes tested for DE) as
the background. With `--hallmark-gmt` (or `--hallmark-msigdbr`) it also tests
MSigDB Hallmark sets with `enricher` (sets of 10 to 500 genes,
Benjamini-Hochberg). All tested terms are written; the `significant` column
marks adjusted P < 0.05 and q < 0.05. These are the settings used for the
GO and Hallmark enrichment of the 2D and 3D neuron comparison (Fig. 2c).

```bash
Rscript de_nested_block.R --counts counts.tsv --meta meta.tsv \
    --condition-col format --reference-level 2D --cluster-col source \
    --out-dir de_results/
Rscript go_enrichment.R --de de_results/de_D1_baseline.csv \
    --up-name higher_in_3D --down-name higher_in_2D \
    --hallmark-gmt h.all.v2024.1.Hs.symbols.gmt --out-dir enrichment/
```

The logFC sign is the non-reference level minus `--reference-level`; check it
before comparing with another DE tool, and name `--up-name` and `--down-name`
to match. The blocked model (D3) is limma on voom weights and reports
moderated t statistics; D1 and D2 report edgeR QL F statistics.
Using a genome-wide background instead of the tested genes inflates
enrichment for any list of expressed genes.
