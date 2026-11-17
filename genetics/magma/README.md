# MAGMA and gene sets

Gene-level GWAS association with MAGMA v1.10 (SNP-wise mean model), turned
into scDRS `.gs` files, plus equal-weight rare-variant gene sets.

SNPs come from the 1000 Genomes EUR reference (`g1000_eur.bim`, GRCh37), so
the gene locations must also be GRCh37: `NCBI37.3.gene.loc` with a ±10 kb
window (`window=10,10`, as in the scDRS release). A GRCh38 gene.loc runs
without error and assigns SNPs to the wrong genes. `run_magma.sh` warns if
either file looks like GRCh38.

```bash
# 1. SNP P N input, from LDSC-munged sumstats or any table with SNP / P / N columns
python prepare_pval_input.py --sumstats scz.sumstats.gz --format ldsc --out magma/scz.pval.txt

# 2. annotation (built once and reused) and gene analysis
MAGMA=magma GENE_LOC=NCBI37.3.gene.loc REF=g1000_eur \
  bash run_magma.sh magma/scz.pval.txt magma/scz

#    large GWAS (height took longer than 2 h as one job): one job per chromosome, then merge
for c in $(seq 1 22); do CHR=$c MAGMA=magma GENE_LOC=... REF=... bash run_magma.sh magma/height.pval.txt magma/height; done
MERGE=1 MAGMA=magma GENE_LOC=... REF=... bash run_magma.sh magma/height.pval.txt magma/height

# 3. optional rare-variant sets (downloads the published gene lists)
python rare_variant_gene_sets.py --out-dir gs/rare

# 4. z-score table, top-1,000 .gs (weight = z), and one combined file for scoring
#    (needs the scdrs CLI on PATH, or --scdrs-bin)
python build_gene_sets.py --genes-out magma/*.genes.out --gene-loc NCBI37.3.gene.loc \
  --out-prefix gs/magma10kb --n-max 1000 --append-gs gs/rare/rare_sets.gs
```

`prepare_pval_input.py` keeps rsIDs only, because the 1000G `.bim` is keyed on
them, and drops every copy of a SNP that occurs more than once (LDSC-munged
files have none). When munged sumstats carry an unsigned Z derived from P, the
P recovered from it is exact, so MAGMA is unaffected.

`build_gene_sets.py` maps Entrez ids to symbols with the same gene.loc used for
the annotation and drops symbols that map to more than one Entrez id.

The rare-variant sets use the published thresholds (see the script header).
SFARI Gene and Gene2Phenotype change between releases, so keep the raw copies
in `<out-dir>/raw/`; the manifest records the download date. The housekeeping
set is a seeded random sample, disjoint from the other sets, and serves as a
negative control.

Check sumstats before use. Two traits with identical SNP / Z columns, or an
implausible N, carry through to both LDSC and MAGMA.
