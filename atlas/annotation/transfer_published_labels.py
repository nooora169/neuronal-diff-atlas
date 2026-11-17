#!/usr/bin/env python3
"""
Attach the published cell-type labels of a dataset to the same cells in an
integrated atlas, joined on (cell barcode, sample), with a recorded fallback for
cells the release does not cover.

Published objects are read with h5py (obs only). Both AnnData obs layouts are
handled (group with categories, and the legacy compound dtype with
uns/<col>_categories). The barcode is the obs index up to the first '-' on both
sides, because suffixes differ between releases.

Fallback (--fallback-cols, deepest level first): the first non-missing value;
the string 'nan' counts as missing. label_source = published / fallback / none.

    python transfer_published_labels.py --published day11.h5 day30.h5 day52.h5 \\
        --pub-label-col celltype --pub-sample-col sample_id \\
        --atlas-obs atlas_obs.csv --atlas-id-col cell_id --atlas-sample-col SampleID \\
        --fallback-cols level_5 level_4 level_3 level_2 level_1 \\
        --report-col Days_fixed --compare-col level_2 --out-dir labels/
"""
import argparse
from pathlib import Path

import h5py
import numpy as np
import pandas as pd


def dec(a):
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in a], dtype=object)

def from_codes(cats, codes):
    # categorical code -1 means missing; plain indexing would return the last category
    codes = np.asarray(codes)
    out = np.asarray(cats, dtype=object)[np.where(codes < 0, 0, codes)]
    out[codes < 0] = None
    return out



def read_obs(path, cols):
    with h5py.File(path, "r") as f:
        obs = f["obs"]
        out = {}
        if isinstance(obs, h5py.Dataset):
            arr = obs[:]
            idx = dec(arr["index"])
            for c in cols:
                if c in arr.dtype.names:
                    cats = f.get(f"uns/{c}_categories")
                    out[c] = from_codes(dec(cats[:]), arr[c]) if cats is not None else dec(arr[c])
        else:
            ix = obs.attrs.get("_index", "index")
            idx = dec(obs[ix.decode() if isinstance(ix, bytes) else ix][:])
            legacy = obs.get("__categories")
            for c in cols:
                if c not in obs:
                    continue
                g = obs[c]
                if isinstance(g, h5py.Group) and "categories" in g:
                    out[c] = from_codes(dec(g["categories"][:]), g["codes"][:])
                elif legacy is not None and c in legacy:
                    out[c] = from_codes(dec(legacy[c][:]), g[:])
                else:
                    v = g[:]
                    out[c] = dec(v) if v.dtype.kind in "SUO" else v
    df = pd.DataFrame(out)
    df["pub_index"] = idx
    df["source_file"] = Path(path).name
    return df


def missing(s):
    return s.astype(str).str.strip().replace({"nan": None, "NaN": None, "None": None, "": None})


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--published", nargs="+", required=True, type=Path, help="published h5ad/h5 files")
    ap.add_argument("--pub-label-col", required=True)
    ap.add_argument("--pub-sample-col", required=True)
    ap.add_argument("--pub-extra-cols", nargs="*", default=[], help="further obs columns to carry over")
    ap.add_argument("--atlas-obs", required=True, type=Path, help="csv of atlas obs")
    ap.add_argument("--atlas-id-col", required=True)
    ap.add_argument("--atlas-sample-col", required=True)
    ap.add_argument("--atlas-query", default=None, help="pandas query selecting the atlas cells to label")
    ap.add_argument("--fallback-cols", nargs="*", default=[])
    ap.add_argument("--report-col", default=None, help="coverage reported per value (e.g. culture day)")
    ap.add_argument("--compare-col", default=None, help="crosstab of this atlas column vs the published label")
    ap.add_argument("--out-dir", required=True, type=Path)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    cols = [args.pub_label_col, args.pub_sample_col] + args.pub_extra_cols
    pub = pd.concat([read_obs(p, cols) for p in args.published], ignore_index=True)
    pub["barcode"] = pub.pub_index.str.split("-").str[0]
    pub = pub.rename(columns={args.pub_sample_col: "_sample", args.pub_label_col: "published_label"})
    dup = pub.duplicated(["barcode", "_sample"], keep=False)
    if dup.any():
        print(f"dropping {int(dup.sum()):,} published cells with a non-unique (barcode, sample) key")
        pub = pub[~dup]

    usecols = [args.atlas_id_col, args.atlas_sample_col] + args.fallback_cols + \
        [c for c in (args.report_col, args.compare_col) if c]
    atlas = pd.read_csv(args.atlas_obs, low_memory=False)
    if args.atlas_query:
        atlas = atlas.query(args.atlas_query)
    atlas = atlas[list(dict.fromkeys(usecols))].copy()
    atlas["barcode"] = atlas[args.atlas_id_col].astype(str).str.split("-").str[0]
    atlas["_sample"] = atlas[args.atlas_sample_col].astype(str)
    m = atlas.merge(pub[["barcode", "_sample", "published_label", "source_file"] + args.pub_extra_cols],
                    on=["barcode", "_sample"], how="left")
    assert len(m) == len(atlas)

    m["label"] = m.published_label
    m["label_source"] = np.where(m.label.notna(), "published", "none")
    if args.fallback_cols:
        fb = pd.Series(None, index=m.index, dtype=object)
        for c in args.fallback_cols:
            fb = fb.where(fb.notna(), missing(m[c]))
        use = m.label.isna() & fb.notna()
        m.loc[use, "label"] = fb[use]
        m.loc[use, "label_source"] = "fallback"
    m.drop(columns=["_sample"]).to_csv(args.out_dir / "labels.csv.gz", index=False)

    hit = m.label_source.eq("published")
    print(f"published labels: {int(hit.sum()):,} / {len(m):,} ({100 * hit.mean():.1f}%); "
          f"fallback {int(m.label_source.eq('fallback').sum()):,}; none {int(m.label_source.eq('none').sum()):,}")
    unmatched = sorted(set(atlas._sample) - set(m.loc[hit, args.atlas_sample_col].astype(str)))
    pd.Series(unmatched, name="sample").to_csv(args.out_dir / "samples_without_match.csv", index=False)
    if args.report_col:
        cov = m.assign(hit=hit).groupby(args.report_col).agg(cells=("hit", "size"), labelled=("hit", "sum"))
        cov["pct"] = (100 * cov.labelled / cov.cells).round(1)
        cov.to_csv(args.out_dir / "coverage.csv")
        print(cov.to_string())
    if args.compare_col:
        pd.crosstab(m.loc[hit, args.compare_col].fillna("<none>"), m.loc[hit, "published_label"]) \
            .to_csv(args.out_dir / f"crosstab_{args.compare_col}_vs_published.csv")
    if args.fallback_cols:
        m.loc[m.label_source.eq("fallback"), "label"].value_counts() \
            .to_csv(args.out_dir / "fallback_label_counts.csv")


if __name__ == "__main__":
    main()
