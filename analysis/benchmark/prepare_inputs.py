import gc
import gzip
import json
import os
import sys
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")
import h5py
import numpy as np
import pandas as pd
from scipy import io, sparse

P = Path(__file__).resolve().parent
S = P.parent / "studies"
for d in ["inputs", "audit", "logs", "references", "rna", "R_results", "tables", "figures"]:
    (P / d).mkdir(exist_ok=True)


def js(o, p):
    p.write_text(json.dumps(o, indent=2, default=str) + "\n", encoding="utf-8")


def collapse(x, genes):
    genes = np.asarray(genes, dtype=str)
    assert not pd.isna(genes).any()
    unique, inv = np.unique(genes, return_inverse=True)
    if len(unique) != len(genes):
        x = (
            sparse.csr_matrix(
                (np.ones(len(genes)), (inv, np.arange(len(genes)))), shape=(len(unique), len(genes))
            )
            @ x
        )
        genes = unique
    x = x.tocsc()
    x.sum_duplicates()
    x.eliminate_zeros()
    x.sort_indices()
    assert np.all(x.data >= 0) and np.all(x.data == np.floor(x.data))
    return x.astype(np.int32), genes


def qc(x, g):
    u = np.asarray(x.sum(0)).ravel()
    n = np.diff(x.indptr)
    mt = np.asarray(x[np.char.startswith(np.asarray(g, str), "MT-")].sum(0)).ravel()
    return pd.DataFrame(
        {
            "umi": u,
            "detected_genes": n,
            "mt_pct": 100 * mt / np.maximum(u, 1),
            "frozen_QC": (u >= 300) & (n >= 200) & (mt / np.maximum(u, 1) <= 0.2),
            "alternative_QC": (n >= 100) & (n <= 2500) & (mt / np.maximum(u, 1) < 0.1),
        }
    )


def save(dataset, sid, x, genes, m):
    o = P / "inputs" / f"{dataset}__{sid}"
    o.mkdir(exist_ok=True)
    if (o / "ready.json").exists():
        return
    x, g = collapse(x, genes)
    m = m.reset_index(drop=True)
    q = qc(x, g)
    for c in q:
        m[c] = q[c].values
    m["dataset"] = dataset
    m["sample"] = sid
    m["provided_cell_set"] = True
    assert m.barcode.is_unique and x.shape == (len(g), len(m))
    sparse.save_npz(o / "counts.npz", x)
    (o / "genes.tsv").write_text("\n".join(g) + "\n", encoding="utf-8")
    m.to_csv(o / "cells.tsv.gz", sep="\t", index=False)
    with gzip.open(o / "counts.mtx.gz", "wb", compresslevel=1) as f:
        io.mmwrite(f, x, field="integer")
    m[["barcode", "frozen_QC", "alternative_QC"]].to_csv(
        o / "r_metadata.tsv", sep="\t", index=False
    )
    js(
        {
            "dataset": dataset,
            "sample": sid,
            "cells": len(m),
            "genes": len(g),
            "nonzero": x.nnz,
            "frozen_QC": int(m.frozen_QC.sum()),
            "alternative_QC": int(m.alternative_QC.sum()),
            "no_unfiltered_droplets": True,
        },
        o / "ready.json",
    )
    print("READY", dataset, sid, len(m), int(m.frozen_QC.sum()), flush=True)


def obs_h5(path):
    out = {}
    with h5py.File(path) as f:
        obs = f["obs"]
        for k in obs:
            if isinstance(obs[k], h5py.Group):
                cat = obs[k]["categories"].asstr()[:]
                codes = obs[k]["codes"][:]
                out[k] = np.where(codes < 0, "", cat[np.maximum(codes, 0)])
            else:
                out[k] = obs[k].asstr()[:]
    return pd.DataFrame(out).set_index("_index")


def hatje():
    raw = pd.read_csv(S / "hatje/raw_metadata/metadata.tsv", sep="\t", index_col=0)
    obs = obs_h5(S / "hatje/annotated.all_merged.h5ad")
    genes = pd.read_csv(S / "hatje/raw_metadata/genes.tsv", sep="\t", header=None)[1].to_numpy()
    print("READ Hatje raw matrix", flush=True)
    x = io.mmread(S / "hatje/raw_matrix.mtx").tocsc()
    assert x.shape == (len(genes), len(raw))
    qall = qc(x, genes)
    qall["barcode"] = raw.index
    qall["sample"] = raw.ID.values
    qall["author_retained"] = raw.index.isin(obs.index)
    qall.to_csv(P / "audit/hatje_all_provided_qc.tsv.gz", sep="\t", index=False)
    qall.groupby("sample").agg(
        provided=("barcode", "size"),
        author_retained=("author_retained", "sum"),
        frozen_QC=("frozen_QC", "sum"),
        alternative_QC=("alternative_QC", "sum"),
    ).to_csv(P / "audit/hatje_preprocessing_losses.tsv", sep="\t")
    ix = raw.index.get_indexer(obs.index)
    assert (ix >= 0).all()
    xx = x[:, ix]
    del x
    gc.collect()
    for sid in sorted(obs.ID.unique()):
        take = np.flatnonzero(obs.ID.to_numpy() == sid)
        m = obs.iloc[take].copy()
        m["barcode"] = m.index
        m["donor"] = m.Donor
        if "HIVE" in sid:
            m["donor"] = {"Donor1": "DonorA", "Donor2": "DonorB", "Donor3": "DonorC"}[
                sid.split("_")[0]
            ]
        m["cd45_domain"] = m.celltype1 != "platelet"
        save("hatje", sid, xx[:, take], genes, m)
    del xx
    gc.collect()


def kwok():
    k = S / "kwok"
    pre = "Kwok-et-al_2023_BD-Rhapsody_whole-blood_"
    # RNA preparation may retain author metadata for audit, but it is not passed to protein adjudication.
    m = pd.read_csv(k / (pre + "cell-metadata.tsv"), sep="\t", index_col=0)
    g = (k / (pre + "RNA-counts_features.tsv")).read_text().splitlines()
    print("READ Kwok RNA counts", flush=True)
    x = io.mmread(k / (pre + "RNA-counts.mtx")).tocsc()
    assert x.shape == (len(g), len(m))
    for sid in sorted(m.sample_id.unique()):
        take = np.flatnonzero(m.sample_id.to_numpy() == sid)
        mm = m.iloc[take].copy()
        mm["barcode"] = mm.index
        mm["donor"] = sid.replace("_CONV", "")
        mm["cd45_domain"] = True
        save("kwok", sid, x[:, take], g, mm)
    del x
    gc.collect()


def abc():
    a = pd.read_csv(S / "abc_atlas/GSE149938_umi_matrix.csv.gz", index_col=0)
    assert a.shape == (7643, 19813)
    x = sparse.csc_matrix(a.to_numpy().T)
    g = a.columns.to_numpy()
    m = pd.DataFrame({"barcode": a.index})
    t = pd.read_csv(S / "audit/abc_sort_identity_map.tsv", sep="\t")
    assert t.barcode.is_unique
    m = m.merge(t, on="barcode", how="left", validate="one_to_one")
    m["donor"] = m.donor_alias.fillna("unmapped")
    m["cd45_domain"] = True
    m["physical_truth"] = np.where(
        m.sort_subtype == "matureN",
        "positive",
        np.where(
            m.sort_subtype.isin(
                [
                    "naiB",
                    "memB",
                    "regB",
                    "CD4T",
                    "CD8T",
                    "kineNK",
                    "toxiNK",
                    "claM",
                    "interM",
                    "nonM",
                ]
            ),
            "negative",
            np.where(
                m.sort_subtype.isin(["metaN", "myeN", "proN"]), "earlier_neutrophil", "unknown"
            ),
        ),
    )
    # One common gene space; sample partitions preserve explicit donor aliases and sort populations.
    for sid in sorted(m.donor.unique()):
        ix = np.flatnonzero(m.donor.to_numpy() == sid)
        save("abc", sid, x[:, ix], g, m.iloc[ix])
    del x, a
    gc.collect()


def plaque():
    inv = pd.read_csv(S / "audit/atherosclerosis_sample_inventory.tsv", sep="\t")
    inv = inv[inv.ADT_features > 0]
    for _, r in inv.iterrows():
        base = S / "atherosclerosis"
        gsm = r.gsm
        f = pd.read_csv(next(base.glob(gsm + "*features*")), sep="\t", header=None)
        bc = gzip.decompress(next(base.glob(gsm + "*barcodes*")).read_bytes()).decode().splitlines()
        mat = io.mmread(next(base.glob(gsm + "*matrix*"))).tocsr()
        rr = (f[2] == "Gene Expression").to_numpy()
        m = pd.DataFrame({"barcode": bc, "donor": r["sample"], "gsm": gsm, "cd45_domain": True})
        save("plaque", gsm, mat[rr], f.loc[rr, 1].to_numpy(), m)
        del mat
        gc.collect()


if __name__ == "__main__":
    for name in sys.argv[1:] or ["hatje", "kwok", "abc", "plaque"]:
        globals()[name]()
    rows = [json.loads(f.read_text()) for f in sorted((P / "inputs").glob("*/ready.json"))]
    pd.DataFrame(rows).to_csv(P / "audit/prepared_inventory.tsv", sep="\t", index=False)
