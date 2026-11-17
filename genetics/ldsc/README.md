# LDSC

Stratified LDSC (`ldsc.py --h2-cts`) enrichment of GWAS heritability in marker
gene sets, one set per cell type or pseudotime bin.

## Steps

1. `select_markers.py` runs one-vs-rest Wilcoxon DE per group and keeps the
   top X% of significant genes by log2FC. It writes one gene list per group,
   plus `markers.txt` with every gene in the object as the background.
2. `annot_l2.sh` builds a binary annotation (gene ±100 kb) and its LD scores
   for one gene list, chromosomes 1-22. Run it for every group and for the
   background.
3. `make_ldcts.sh` writes the `.ldcts` file. Each group is tested together with
   the background annotation, so the test asks whether the group's genes carry
   more heritability than the genes of the object as a whole (for the atlas,
   its 7,000 HVGs).
4. Munge the GWAS. The first 15 atlas traits went through
   `munge_sumstats_custom.py`, which derives an unsigned Z from P for files
   without a usable signed effect (12 of the 15); later traits went through
   LDSC's `munge_sumstats.py` with `--merge-alleles w_hm3.snplist`. Then run
   `ldsc.py --h2` per trait and `sumstats_qc.py`, which marks each trait PASS, LOW_POWER (h2 z 4-7) or FAIL
   (too few SNPs, h2 z < 4, or Z identical to another file).
5. `h2cts.sh` runs `--h2-cts` for one trait against all groups, with the
   baseline model, HapMap3 weights without HLA and `--overlap-annot`.
6. `collect_results.py` gathers the results into one long table: z, the
   coefficient scaled within trait, and BH q across the groups of one trait in
   one system. `downstream_enrichment.py` draws heatmaps and line plots. `compare_systems.py` compares model systems with traits as
   the paired unit.

```bash
export LDSC_REPO=ldsc GENE_COORD=Gene2Pos_mod.ldscRef \
       PLINK=1000G_EUR_Phase3_plink/1000G.EUR.QC. HM3=1000G_EUR_Phase3_plink/hm. \
       BASELINE=1000G_EUR_Phase3_baseline/baseline. WEIGHTS=weights_hm3_no_hla/weights. \
       FRQ=1000G_Phase3_frq/1000G.mac5eur.
python select_markers.py --h5ad atlas.h5ad --pseudotime-col dpt_pseudotime --n-bins 20 \
    --min-cells 900 --top-pct 30 --out-dir markers/
for f in markers/*.txt; do bash annot_l2.sh "$f" "$(basename "$f" .txt)" annots/; done
bash make_ldcts.sh annots/ markers > bins.ldcts
bash h2cts.sh scz.sumstats.gz bins.ldcts results/scz
python collect_results.py --results-dir results --system 2D --out ldsc_2d.csv
```

On a cluster, run step 2 as one job per gene list and step 5 as one job per
trait; `../../hpc/` has SLURM templates and the resources we used.

## Requirements

LDSC (`make_annot.py`, `ldsc.py`) is Python 2. Clone
[bulik/ldsc](https://github.com/bulik/ldsc), set up its own environment, and
put that environment first on `PATH` before calling the shell scripts. The
Python scripts in this folder run in the main Python 3 environment.

Reference files (public downloads, not included): 1000G EUR Phase 3 PLINK
files and HapMap3 SNP lists, the baseline model LD scores, `weights_hm3_no_hla`,
1000G allele frequencies, and `w_hm3.snplist`.

The 1000G PLINK files are GRCh37, so the gene coordinate file must be GRCh37
too. A GRCh38 file shifts every window without an error. The same holds for
MAGMA (`../magma/`).

## Notes

- Annotations are binary gene-set membership, not continuous per-gene weights.
- When Z is derived from P it has no sign. That is fine for `--h2-cts`, which
  uses Z^2, but not for `--rg`.
- Before running, check sumstats for implausible N and for two traits with
  identical SNP / Z columns. Neither stops LDSC.
- Record the LDSC version from each run's `.log`.
