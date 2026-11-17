#!/usr/bin/env python3
"""
Rare-variant and monogenic gene sets as an equal-weight scDRS .gs file, scored
next to the MAGMA sets. Thresholds are the published ones:

  sfari_s1          SFARI Gene score 1 (live list; keep the dated raw copy)
  sfari_s12         SFARI Gene score 1 or 2
  asd_fu2022        Fu et al. 2022 autism TADA, FDR <= 0.05
  ddd_kaplanis2020  Kaplanis et al. 2020 DeNovoWEST significant
  ddg2p_neuro       Gene2Phenotype DD panel, definitive/strong, with an intellectual
                    disability, developmental delay or seizure HPO term
  schema_fdr        SCHEMA (Singh et al. 2022), Q meta < 0.05
  hk_control        housekeeping genes (Eisenberg & Levanon 2013): a seeded random
                    sample, not overlapping the other sets, as a negative control

Writes <out-dir>/rare_sets.gs, rare_sets_manifest.tsv, one <set>.txt per set,
and the downloaded files under <out-dir>/raw/.

    python rare_variant_gene_sets.py --out-dir gs/rare
"""
import argparse
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

URL = {
    "sfari": "https://gene.sfari.org//wp-content/themes/sfari-gene/utilities/download-csv.php?api-endpoint=genes",
    "fu": "https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-022-01104-0/MediaObjects/41588_2022_1104_MOESM3_ESM.xlsx",
    "ddd": "https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-020-2832-5/MediaObjects/41586_2020_2832_MOESM4_ESM.xlsx",
    "g2p": "https://ftp.ebi.ac.uk/pub/databases/gene2phenotype/G2P_data_downloads/2026_10_28/DDG2P_2026-10-28.csv.gz",
    "schema": "https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-022-04556-w/MediaObjects/41586_2022_4556_MOESM3_ESM.xlsx",
    "hk": "https://www.tau.ac.il/~elieis/HKG/HK_genes.txt",
}
FILE = {"sfari": "SFARI-Gene_genes.csv", "fu": "Fu2022_MOESM3.xlsx", "ddd": "Kaplanis2020_MOESM4.xlsx",
        "g2p": "DDG2P.csv.gz", "schema": "Singh2022_MOESM3.xlsx", "hk": "HK_genes.txt"}
NEURO_HPO = "HP:0001249|HP:0001263|HP:0012758|HP:0001250"
CITATION = {
    "sfari_s1": "SFARI Gene", "sfari_s12": "SFARI Gene",
    "asd_fu2022": "Fu et al. 2022 Nat Genet 10.1038/s41588-022-01104-0",
    "ddd_kaplanis2020": "Kaplanis et al. 2020 Nature 10.1038/s41586-020-2832-5",
    "ddg2p_neuro": "Gene2Phenotype DDG2P; Thormann et al. 2019 10.1038/s41467-019-10016-3",
    "schema_fdr": "Singh et al. 2022 Nature 10.1038/s41586-022-04556-w",
    "hk_control": "Eisenberg & Levanon 2013 Trends Genet 10.1016/j.tig.2013.05.010",
}


def col(df, name):
    # supplementary tables are inconsistent about case, spaces and separators
    norm = lambda s: s.lower().replace(" ", "").replace("_", "").replace("-", "")
    return df[{norm(c): c for c in df.columns}[norm(name)]]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--g2p-url", default=URL["g2p"], help="DDG2P release csv.gz (releases are dated)")
    ap.add_argument("--n-control", type=int, default=285, help="size of the housekeeping control set")
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()
    URL["g2p"] = args.g2p_url
    raw = args.out_dir / "raw"
    raw.mkdir(parents=True, exist_ok=True)

    def get(k):
        f = raw / FILE[k]
        if not f.exists():
            req = urllib.request.Request(URL[k], headers={"User-Agent": "Mozilla/5.0 (research script)"})
            f.write_bytes(urllib.request.urlopen(req, timeout=300).read())
        return f

    sets = {}
    sf = pd.read_csv(get("sfari"))
    score = pd.to_numeric(col(sf, "gene-score"), errors="coerce")
    sets["sfari_s1"] = col(sf, "gene-symbol")[score == 1]
    sets["sfari_s12"] = col(sf, "gene-symbol")[score.isin([1, 2])]
    fu = pd.read_excel(get("fu"), sheet_name="Supplementary Table 11")
    sets["asd_fu2022"] = col(fu, "gene")[pd.to_numeric(col(fu, "FDR_TADA_ASD"), errors="coerce") <= 0.05]
    dd = pd.read_excel(get("ddd"))
    sets["ddd_kaplanis2020"] = col(dd, "symbol")[col(dd, "significant").astype(str).str.lower() == "true"]
    g2 = pd.read_csv(get("g2p"))
    neuro = col(g2, "phenotypes").astype(str).str.contains(NEURO_HPO)
    conf = col(g2, "confidence").astype(str).str.lower().isin(["definitive", "strong"])
    sets["ddg2p_neuro"] = col(g2, "gene symbol")[conf & neuro]
    sc = pd.read_excel(get("schema"), sheet_name="Table S5 - Gene Results")
    sets["schema_fdr"] = col(sc, "Gene Symbol")[pd.to_numeric(col(sc, "Q meta"), errors="coerce") < 0.05]
    sets = {k: sorted(set(v.dropna().astype(str).str.strip()) - {""}) for k, v in sets.items()}

    hk = pd.read_csv(get("hk"), sep="\t", header=None)[0].astype(str).str.strip()
    pool = sorted(set(hk) - set().union(*sets.values()))
    sets["hk_control"] = sorted(np.random.default_rng(args.seed).choice(pool, args.n_control, replace=False))

    # the SFARI list changes over time: record when the raw copy was downloaded
    accessed = time.strftime("%Y-%m-%d", time.localtime((raw / FILE["sfari"]).stat().st_mtime))
    meta = []
    for k, genes in sets.items():
        (args.out_dir / f"{k}.txt").write_text("\n".join(genes) + "\n")
        meta.append({"tag": k, "kind": "control" if k == "hk_control" else "rare", "n_genes": len(genes),
                     "citation": CITATION[k], "accessed": accessed if k.startswith("sfari") else ""})
    gs = pd.DataFrame({"TRAIT": list(sets), "GENESET": [",".join(f"{g}:1.0" for g in v) for v in sets.values()]})
    gs.to_csv(args.out_dir / "rare_sets.gs", sep="\t", index=False)
    meta = pd.DataFrame(meta)
    meta.to_csv(args.out_dir / "rare_sets_manifest.tsv", sep="\t", index=False)
    print(meta.to_string(index=False))


if __name__ == "__main__":
    main()
