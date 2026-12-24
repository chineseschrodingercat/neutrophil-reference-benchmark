import sys

import h5py
import numpy as np
import pandas as pd
from common import (
    BENCHMARK_DIR,
    STUDY_DIR,
    D,
    S,
    W,
    X,
    loadbin,
    rd,
    save_data,
    seed,
    write,
)
from scipy import sparse


def liu():
    x, g = loadbin("liu")
    y, b = loadbin("liu", "CITE")
    keys = (X / "liu" / "barcodes.txt").read_text().splitlines()
    fields = "barcode Sample Subject Timepoint Class BatchSort Sorted nCount_RNA nCount_CITE days_since_onset percent.mito adjustedcelltype sample_name sample_label".split()
    d = rd(STUDY_DIR / "audit/covid_object_metadata.tsv.gz", usecols=fields)
    assert d.barcode.is_unique and len(d) == 411902
    d = d[d.Sorted == "N"].reset_index(drop=True)
    assert (
        len(d) == len(keys) == 260456
        and d.Subject.nunique() == 47
        and np.array_equal(keys, d.barcode)
    )
    assert np.array_equal(d.nCount_RNA, x.sum(axis=0).A1) and np.array_equal(
        d.nCount_CITE, y.sum(axis=0).A1
    )
    assert not d.Subject.isin(["SHD8", "HDML_bc", "HDVO_bc"]).any()
    a = (
        d.groupby(["Subject", "Class", "Timepoint", "Sample", "BatchSort"], dropna=False)
        .agg(
            cells=("barcode", "size"),
            tso_min=("days_since_onset", "min"),
            tso_max=("days_since_onset", "max"),
        )
        .reset_index()
    )
    assert (a.tso_min.fillna(-1) == a.tso_max.fillna(-1)).all()
    a1 = rd(S / "liu_A1_PBMC.tsv")
    e = a1[["subject_id", "visit", "days_from_symptom_onset_to_sample_drawn"]].drop_duplicates()
    z = a.merge(e, left_on=["Subject", "Timepoint"], right_on=["subject_id", "visit"], how="left")
    write(z, W / "audit/liu_samples.tsv")
    first = a.groupby("Subject").tso_min.min()
    late = first[first >= 30].index
    print("late", list(late), "repeated", a.groupby("Subject").size().value_counts().to_dict())
    for batch, frame in d.groupby("BatchSort", sort=True):
        name = "Liu_" + batch
        if (D / name / "ready.json").exists():
            continue
        ii = frame.index.to_numpy()
        a = pd.DataFrame(y[:, ii].T.toarray(), columns=b, index=frame.barcode)
        m = frame[
            [
                "barcode",
                "Sample",
                "Subject",
                "Timepoint",
                "Class",
                "BatchSort",
                "days_since_onset",
                "sample_name",
                "sample_label",
            ]
        ].rename(columns=dict(Sample="sample", Subject="subject", BatchSort="batch"))
        m["late"] = m.subject.isin(late)
        m["author_mixed"] = frame.adjustedcelltype.fillna("").str.contains(
            r"Dblt|doublet|mixed", case=False, regex=True
        )
        write(
            frame[["barcode", "adjustedcelltype", "Sample", "Subject"]],
            W / "audit" / (name + "_context.tsv.gz"),
        )
        v = save_data(name, x[:, ii], g, m, a)
        print(
            "MT max fraction difference",
            np.max(np.abs(v.mt_pct.to_numpy() / 100 - frame["percent.mito"].to_numpy())),
        )


def reference():
    x, g = loadbin("reference")
    s = rd(X / "reference/meta.tsv")
    assert np.array_equal(s.umi, x.sum(axis=0).A1)
    assert s.barcode.is_unique
    s["keep"] = (s.group != "other") & (s.subgroup != "Doublet") & s.group.notna()
    rng = np.random.default_rng(seed)
    ix = np.sort(
        np.concatenate(
            [
                rng.choice(q.index, min(2500, len(q)), replace=False)
                for _, q in s[s.keep].groupby("group", sort=True)
            ]
        )
    )
    s["train"] = s.index.isin(ix)
    write(s, W / "audit/Sinha_reference_rows.tsv.gz")
    m = s.loc[ix, ["barcode", "sample", "group", "subgroup"]].copy()
    m["subject"] = m["sample"]
    m["batch"] = "Sinha"
    print(m.groupby("group").size())
    if not (D / "Training/ready.json").exists():
        save_data("Training", x[:, ix], g, m)
    kg = []
    for k in (1, 2):
        f = next((W.parent / "external/Kaiser_10402868").glob(f"sepsis{k}*h5"))
        with h5py.File(f) as h:
            a = h["matrix/features"]
            names = a["name"].asstr()[:]
            types = a["feature_type"].asstr()[:]
            kg.append(set(names[types == "Gene Expression"]))
    sets = [set(g), set((X / "liu/RNA_features.txt").read_text().splitlines()), *kg]
    for tag in ("kwok", "plaque", "hatje", "abc"):
        p = next((BENCHMARK_DIR / "inputs").glob(tag + "__*/genes.tsv"))
        sets.append(set(p.read_text().splitlines()))
    common = sorted(set.intersection(*sets))
    print("genes common=", len(common))
    (X / "shared_genes.txt").write_text("\n".join(common) + "\n")


def original(ds):
    folders = sorted((BENCHMARK_DIR / "inputs").glob(ds + "__*"))
    groups = {}
    for p in folders:
        if ds == "hatje":
            row = rd(BENCHMARK_DIR / "rna" / (p.name + ".tsv.gz"), nrows=1)
            tag = "Hatje_" + row.technology.iloc[0]
        else:
            tag = ds.capitalize()
        groups.setdefault(tag, []).append(p)
    for tag, paths in groups.items():
        if (D / tag / "ready.json").exists():
            continue
        counts = []
        meta = []
        gene = None
        for p in paths:
            a = rd(
                p / "cells.tsv.gz",
                usecols=[
                    "barcode",
                    "donor",
                    "sample",
                    "frozen_QC",
                    "alternative_QC",
                    "cd45_domain",
                ],
            )
            genes0 = (p / "genes.tsv").read_text(encoding="utf8").splitlines()
            if gene is None:
                gene = genes0
            assert gene == genes0
            a["batch"] = tag
            a["subject"] = a.donor.astype(str)
            a["analysis"] = a.cd45_domain if ds == "hatje" else True
            if ds == "hatje":
                a["tissue"] = rd(BENCHMARK_DIR / "rna" / (p.name + ".tsv.gz"), nrows=1).tissue.iloc[
                    0
                ]
            counts.append(sparse.load_npz(p / "counts.npz"))
            meta.append(a)
        m = save_data(
            tag,
            sparse.hstack(counts, format="csc"),
            np.array(gene),
            pd.concat(meta, ignore_index=True),
        )
        assert m.primary.equals(m.frozen_QC) and m.alt.equals(m.alternative_QC)


if __name__ == "__main__":
    for tag in sys.argv[1:]:
        if tag == "liu":
            liu()
        elif tag == "ref":
            reference()
        else:
            original(tag)
