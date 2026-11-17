# Single-cell atlas of in vitro neuronal differentiation: analysis code

Code for an scRNA-seq atlas of iPSC-derived neuronal differentiation that
integrates 2D cultures, 3D organoids and fetal reference data, and maps GWAS
and rare-variant risk genes onto it with S-LDSC, MAGMA and scDRS. Each script
takes its inputs and outputs as command-line arguments (`--help`). No data are
included.

## Layout

| folder | contents |
|---|---|
| `genetics/scdrs/` | scDRS scoring with control genes matched on gene length, group tables, diagnostics |
| `genetics/magma/` | MAGMA gene analysis (NCBI37.3, ±10 kb), scDRS gene sets, rare-variant and sensitivity gene sets |
| `genetics/ldsc/` | marker gene sets, annotations and LD scores, `--h2-cts`, sumstats QC, result tables |
| `hpc/` | SLURM templates for the genetics steps, and the compute resources our runs used (`compute_resources.tsv`) |
| `atlas/` | QC, integration, annotation, pseudotime and trajectories, pseudobulk, fetal age mapping, composition, differential expression, gene modules, protocol comparison |
| `tests/smoke/` | end-to-end test of the genetics scripts on synthetic data |

Each folder has its own README with the method details and an example command.

## Genetics, in order

1. LDSC: `genetics/ldsc/select_markers.py` → `annot_l2.sh` (per gene list) →
   `make_ldcts.sh` → munge and `sumstats_qc.py` → `h2cts.sh` (per trait) →
   `collect_results.py`.
2. MAGMA: `genetics/magma/prepare_pval_input.py` → `run_magma.sh` →
   `build_gene_sets.py` (top 1,000 genes, weight = z), optionally with
   `rare_variant_gene_sets.py` and `gene_set_variants.py`.
3. scDRS: `genetics/scdrs/build_scoring_object.py` →
   `score_matched_controls.py --mode fine` (per trait on large objects) →
   `group_tables.py`, `diagnostics.py`.

Use the same genome build for SNPs and gene coordinates in both MAGMA and LDSC.
The 1000 Genomes reference is GRCh37; a GRCh38 gene file runs without error and
assigns SNPs to the wrong genes.

On a cluster, `hpc/submit.sh` runs these steps as SLURM arrays from one
`config.sh`. The atlas objects scored here had up to 1.66 million cells; see
`hpc/compute_resources.tsv` for memory and run times.

## Setup

```bash
python -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt
bash genetics/scdrs/patch_scdrs_numpy2.sh python   # scDRS 1.0.2 group analysis on NumPy >= 2
bash tests/smoke/run_smoke.sh python               # a few minutes
```

LDSC is Python 2 ([bulik/ldsc](https://github.com/bulik/ldsc)) and needs its
own environment. MAGMA is a standalone binary
([cncr.nl/research/magma](https://cncr.nl/research/magma)). The R packages are
listed at the end of `requirements.txt`.

## Citation

Please cite the paper (preprint on bioRxiv, link to follow); `CITATION.cff`
has the details.

## License

MIT, see `LICENSE`.
