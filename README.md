# Single-cell atlas of in vitro neuronal differentiation: analysis code

Code for the analyses in Assaf et al., "Single cell atlas of in vitro neuronal
differentiation" (preprint on bioRxiv, link to follow). Each script takes its
inputs and outputs as command-line arguments; run it with `--help` for usage.
No data are included.

| folder | contents |
|---|---|
| `genetics/scdrs/` | scDRS scoring with gene-length-matched controls, group tables, diagnostics |
| `genetics/magma/` | MAGMA gene analysis and gene sets (GWAS, rare-variant, sensitivity variants) |
| `genetics/ldsc/` | marker gene sets, S-LDSC annotations and `--h2-cts`, sumstats QC, result tables |
| `hpc/` | SLURM templates for the genetics steps; `compute_resources.tsv` lists memory and run times |
| `atlas/` | QC, integration, annotation, pseudotime and trajectories, pseudobulk, fetal age mapping, composition, differential expression and GO enrichment, gene modules, protocol comparison |

## Setup

```bash
pip install -r requirements.txt
bash genetics/scdrs/patch_scdrs_numpy2.sh python   # scDRS 1.0.2 group analysis on NumPy >= 2
```

LDSC (Python 2) and MAGMA are installed separately; R packages are listed at
the end of `requirements.txt`.

## Citation

If you use this code, please cite the paper (see `CITATION.cff`) and the
methods it builds on:

Genetics
- scDRS: Zhang et al. 2022, Nat Genet. doi:10.1038/s41588-022-01167-z
- LD score regression: Bulik-Sullivan et al. 2015, Nat Genet. doi:10.1038/ng.3211
- Stratified LDSC: Finucane et al. 2015, Nat Genet. doi:10.1038/ng.3404
- LDSC-SEG (`--h2-cts`): Finucane et al. 2018, Nat Genet. doi:10.1038/s41588-018-0081-4
- MAGMA: de Leeuw et al. 2015, PLoS Comput Biol. doi:10.1371/journal.pcbi.1004219
- 1000 Genomes reference: The 1000 Genomes Project Consortium 2015, Nature. doi:10.1038/nature15393

Rare-variant gene sets
- SFARI Gene: Abrahams et al. 2013, Mol Autism. doi:10.1186/2040-2392-4-36
- Autism rare variants: Fu et al. 2022, Nat Genet. doi:10.1038/s41588-022-01104-0
- Developmental disorders: Kaplanis et al. 2020, Nature. doi:10.1038/s41586-020-2832-5
- Gene2Phenotype: Thormann et al. 2019, Nat Commun. doi:10.1038/s41467-019-10016-3
- SCHEMA: Singh et al. 2022, Nature. doi:10.1038/s41586-022-04556-w
- Housekeeping genes: Eisenberg & Levanon 2013, Trends Genet. doi:10.1016/j.tig.2013.05.010

Single-cell analysis
- Scanpy: Wolf et al. 2018, Genome Biol. doi:10.1186/s13059-017-1382-0
- scPoli: De Donno et al. 2023, Nat Methods. doi:10.1038/s41592-023-02035-2
- scArches: Lotfollahi et al. 2022, Nat Biotechnol. doi:10.1038/s41587-021-01001-7
- scVI: Lopez et al. 2018, Nat Methods. doi:10.1038/s41592-018-0229-2
- scANVI: Xu et al. 2021, Mol Syst Biol. doi:10.15252/msb.20209620
- Snapseed and the brain marker hierarchy: He et al. 2024, Nature. doi:10.1038/s41586-024-08172-8
- Leiden: Traag et al. 2019, Sci Rep. doi:10.1038/s41598-019-41695-z
- Diffusion pseudotime: Haghverdi et al. 2016, Nat Methods. doi:10.1038/nmeth.3971
- tradeSeq: Van den Berge et al. 2020, Nat Commun. doi:10.1038/s41467-020-14766-3
- propeller: Phipson et al. 2022, Bioinformatics. doi:10.1093/bioinformatics/btac582
- edgeR: Robinson et al. 2010, Bioinformatics. doi:10.1093/bioinformatics/btp616
- limma: Ritchie et al. 2015, Nucleic Acids Res. doi:10.1093/nar/gkv007
- clusterProfiler 4.0: Wu et al. 2021, Innovation. doi:10.1016/j.xinn.2021.100141
- MSigDB Hallmark: Liberzon et al. 2015, Cell Syst. doi:10.1016/j.cels.2015.12.004

## License

MIT, see `LICENSE`.
