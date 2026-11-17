# Annotation

`snapseed_annotate.py` assigns cell types with
[Snapseed](https://github.com/devsystemslab/snapseed): it clusters the object
(Leiden), scores each cluster against a marker-gene hierarchy (AUROC) and
assigns the deepest hierarchy node each cluster resolves to. With
`--known-labels-col`, cells that already have a label are used to report
agreement and the hierarchy levels of the remaining cells are filled from the
ancestor chain of their call. `markers/brain_markers.yaml` is the hierarchy used
for the atlas (name -> `{marker_genes, subtypes}`, any depth); replace it for
another tissue.

```bash
pip install "git+https://github.com/devsystemslab/snapseed.git"
python snapseed_annotate.py --h5ad query.h5ad --resolution 1.1 \
    --marker-yaml markers/brain_markers.yaml --out query_annotated.h5ad
```

The default Leiden resolution (1.1) is the one the atlas used. `X` must hold
raw counts, and the written object has log-normalised `X`. Recent JAX releases
removed `jnp.trapz`, which Snapseed's AUROC scoring calls; replace it with
`jnp.trapezoid` in the installed package if the import or scoring fails.

`transfer_published_labels.py` joins a dataset's published cell-type labels
onto the same atlas cells (key: barcode and sample), with a recorded fallback
from atlas label columns for cells the release excludes (for example edited
lines or cells removed by the authors' QC). It was used for the 2D dopaminergic
data (Jerber et al. 2021, Zenodo record 4651413: per-day objects, `celltype`
P_FPP / FPP / NB / DA / ...).

```bash
python transfer_published_labels.py --published day11.h5 day30.h5 day52.h5 \
    --pub-label-col celltype --pub-sample-col sample_id \
    --atlas-obs atlas_obs.csv --atlas-id-col cell_id --atlas-sample-col sample \
    --fallback-cols level_5 level_4 level_3 level_2 level_1 \
    --report-col day --compare-col level_2 --out-dir labels/
```

Check `samples_without_match.csv` and the unmatched cells before using fallback
labels in a lineage selection.
