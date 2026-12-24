import hashlib
import json
import os
from pathlib import Path

for v in "OMP_NUM_THREADS OPENBLAS_NUM_THREADS MKL_NUM_THREADS NUMEXPR_NUM_THREADS".split():
    os.environ[v] = "2"
import numpy as np
import pandas as pd
from scipy import sparse

W = Path(__file__).resolve().parent
V = W.parent
ROOT = Path(os.environ.get("BENCHMARK_ROOT", V))
R = ROOT
ANNOTATION_DIR = R / "annotation"
QUALITY_DIR = R / "quality"
D = ANNOTATION_DIR / "data"
X = ANNOTATION_DIR / "inputs"
A = ROOT
DEPTH_DIR = A / "depth"
STUDY_DIR = A / "studies"
BENCHMARK_DIR = A / "benchmark"
T = ROOT / "benchmark/tables"
O = W / "results"
O.mkdir(exist_ok=True)
C = W / "cache"
C.mkdir(exist_ok=True)
SEED = 241226


def hash_file(f):
    with Path(f).open("rb") as g:
        return hashlib.file_digest(g, "sha256").hexdigest()


def rd(p, **kw):
    return pd.read_csv(p, sep="\t", low_memory=False, **kw)


def write(data, p):
    p = Path(p)
    p.parent.mkdir(parents=True, exist_ok=True)
    data.to_csv(
        p,
        index=False,
        sep="\t",
        float_format="%.11g",
        compression={"method": "gzip", "compresslevel": 4, "mtime": 0}
        if p.suffix == ".gz"
        else None,
    )


def save(f, d):
    Path(f).write_text(json.dumps(d, ensure_ascii=False, indent=2, default=str), encoding="utf8")


def read(f):
    return json.loads(Path(f).read_text(encoding="utf8"))


def genes(p):
    return np.array((p / "genes.txt").read_text(encoding="utf8").splitlines())


def idx(g, k):
    v = pd.Index(g).get_indexer(k)
    assert min(v) >= 0 and len(set(v)) == len(v)
    return v


def norm(x, umi):
    s = (
        x.tocsr()
        .astype(np.float64)
        .multiply((1e4 / np.maximum(1, np.asarray(umi)))[:, None])
        .tocsr()
    )
    np.log1p(s.data, out=s.data)
    return s


def data(tag):
    p = D / tag
    g = genes(p)
    m = rd(p / "meta.tsv.gz")
    x = sparse.load_npz(p / "rna.npz").T.tocsr()
    assert x.shape == (len(m), len(g)) and m.id.is_unique and pd.Index(g).is_unique
    assert np.array_equal(m.umi, x.sum(axis=1).A1) and np.array_equal(m.n_genes, np.diff(x.indptr))
    return x, g, m


def load_calls(tag, m):
    r = []
    for sm, z in m.groupby("sample", sort=False):
        stem = tag.lower() + "__" + sm
        c = rd(
            BENCHMARK_DIR / "rna" / (stem + ".tsv.gz"),
            usecols=[
                "barcode",
                "M4_anchor_identity",
                "CellTypist_Low_label",
                "CellTypist_High_label",
                "CellTypist_Low_identity",
                "CellTypist_High_identity",
                "neut_hits",
                "NK_hits",
                "monocyte_hits",
                "T_hits",
                "B_hits",
                "epithelial_hits",
                "erythroid_hits",
                "hit_FCGR3B",
                "hit_CSF3R",
                "hit_CXCR2",
                "hit_CEACAM8",
                "hit_LTF",
            ],
        )
        s = rd(BENCHMARK_DIR / "R_results" / stem / "SingleR.tsv.gz")
        if tag == "Abc":
            ref = rd(
                BENCHMARK_DIR / "inputs" / stem / "cells.tsv.gz",
                usecols=["barcode", "physical_truth", "sort_subtype", "donor_alias", "source_file"],
            )
            ref["reference"] = ref.physical_truth.replace({"earlier_neutrophil": "unknown"})
        else:
            ref = rd(
                BENCHMARK_DIR / "references" / (stem + ".tsv.gz"),
                usecols=["barcode", "protein_reference"],
            ).rename(columns={"protein_reference": "reference"})
        a = c.merge(s, on="barcode", validate="one_to_one").merge(
            ref, on="barcode", validate="one_to_one"
        )
        assert len(a) == len(c) == len(s) == len(ref) == len(z)
        a = a.set_index("barcode").loc[z.barcode]
        a.index = z.index
        r.append(a)
    d = pd.concat(r).loc[m.index]
    for k in ["Seurat", "SCN", "scANVI", "ScType", "CTref"]:
        q = rd(D / tag / (k + ".tsv.gz"))
        assert q.id.equals(m.id)
        for h in ["label", "call", "rejected"]:
            d[k + "_" + h] = q[h]
    return pd.concat([m, d], axis=1)


CT = {
    "Low": A / "markers/reference_model/Immune_All_Low.pkl",
    "High": A / "markers/reference_model/Immune_All_High.pkl",
}
targets = ["Neutrophils", "Granulocytes", "Neutrophil-myeloid progenitor", "Neutrophil"]
markers = ["FCGR3B", "CSF3R", "CXCR2", "CEACAM8", "FPR1", "LTF", "MPO", "ELANE", "MMP8", "MMP9"]
hvg = (X / "hvgs.txt").read_text().splitlines()
common = (X / "shared_genes.txt").read_text().splitlines()
