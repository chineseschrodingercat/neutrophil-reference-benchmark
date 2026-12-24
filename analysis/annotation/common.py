import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

W = Path(__file__).resolve().parent
ARC = W.parent
STUDY_DIR = ARC / "studies"
BENCHMARK_DIR = ARC / "benchmark"
DEPTH_DIR = ARC / "depth"
D = W / "data"
X = W / "inputs"
S = W / "sources"
O = W / "results"
seed = 241226
for p in (D, X, S, O, W / "models", W / "audit"):
    p.mkdir(exist_ok=True)


def H(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def jwrite(p, d):
    p.write_text(json.dumps(d, indent=2, ensure_ascii=False, default=str), encoding="utf8")


assert H(W / "PROTOCOL.md") == json.loads((W / "protocol.json").read_text())["sha256"]


def loadbin(folder, assay="RNA"):
    path = X / folder
    assert (path / "SUCCESS").is_file()
    g = (path / (assay + "_features.txt")).read_text(encoding="utf8").splitlines()
    b = [np.fromfile(path / (assay + "." + k), dtype="<i4") for k in ["x", "i", "p"]]
    x = sparse.csc_matrix(tuple(b), shape=(len(g), len(b[-1]) - 1))
    x.eliminate_zeros()
    assert len(g) == len(set(g)) and x.has_canonical_format
    return x, np.array(g)


def write(d, f):
    tmp = f.with_name("tmp_" + f.name)
    d.to_csv(
        tmp,
        sep="\t",
        index=False,
        float_format="%.11g",
        compression={"method": "gzip", "mtime": 0, "compresslevel": 3}
        if f.suffix == ".gz"
        else None,
    )
    tmp.replace(f)


def rd(f, **kwargs):
    return pd.read_csv(f, sep="\t", low_memory=False, **kwargs)


def data_dirs(prefixes):
    return [
        d
        for d in sorted(D.iterdir())
        if d.is_dir()
        and any(d.name.startswith(k) for k in prefixes)
        and (d / "ready.json").is_file()
    ]


def merge_rows(x, g):
    genes, ix = np.unique(g, return_inverse=True)
    if len(genes) == len(g):
        return x, g
    return (
        sparse.csr_matrix(
            (np.ones(len(g), dtype=np.int32), (ix, np.arange(len(ix)))), shape=(len(genes), len(g))
        )
        @ x
    ).tocsc(), genes


def genes(p):
    return np.array((p / "genes.txt").read_text(encoding="utf8").splitlines())


def rowindex(g, k):
    ii = pd.Index(g).get_indexer(k)
    assert min(ii) >= 0, (np.asarray(k)[ii < 0])[:15]
    return ii


def save_data(name, x, g, meta, adt=None):
    f = D / name
    f.mkdir(exist_ok=True)
    if (f / "ready.json").exists():
        raise FileExistsError(f)
    x, g = merge_rows(x, np.asarray(g))
    x = x.tocsc()
    x.sum_duplicates()
    x.sort_indices()
    x.eliminate_zeros()
    assert np.issubdtype(x.dtype, np.integer) and x.data.min() > 0
    assert x.shape == (len(g), len(meta))
    m = meta.reset_index(drop=True).copy()
    m["id"] = [name + f".C{i:07}" for i in range(len(m))]
    assert not m.duplicated(["sample", "barcode"]).any()
    assert not m[["subject", "sample"]].isna().any(axis=None)
    u = np.asarray(x.sum(0)).ravel().astype(np.int64)
    ng = np.diff(x.indptr)
    mtmask = np.char.startswith(g.astype(str), "MT-")
    mt = np.asarray(x[mtmask].sum(axis=0)).ravel().astype(np.int64)
    m["umi"] = u
    m["n_genes"] = ng
    m["mt_counts"] = mt
    m["mt_pct"] = 100 * mt / np.maximum(1, u)
    m["primary"] = (u >= 300) & (ng >= 200) & (mt * 5 <= u)
    m["alt"] = (ng >= 100) & (ng <= 2500) & (mt * 10 < u)
    m["source"] = True
    m["cluster_domain"] = name
    if "analysis" not in m:
        m["analysis"] = True
    if adt is not None:
        assert adt.index.is_unique and np.array_equal(adt.index, m.barcode)
        a = adt.reset_index(drop=True).copy()
        a.insert(0, "id", m.id)
        write(a, f / "adt.tsv.gz")
    sparse.save_npz(f / "rna.npz", x.astype(np.int32), compressed=False)
    (f / "genes.txt").write_text("\n".join(g) + "\n", encoding="utf8")
    write(m, f / "meta.tsv.gz")
    print(
        name,
        x.shape,
        "primary",
        int(m.primary.sum()),
        "alt",
        int(m.alt.sum()),
        "MT genes",
        int(mtmask.sum()),
        flush=True,
    )
    jwrite(
        f / "ready.json",
        dict(
            name=name,
            n=x.shape[1],
            features=len(g),
            mt=int(mtmask.sum()),
            files={k.name: H(k) for k in f.iterdir() if k.is_file()},
        ),
    )
    return m


def mtx_bin(folder, x):
    folder.mkdir(exist_ok=True, parents=True)
    x = x.tocsc()
    for key, y in [("i", x.indices), ("p", x.indptr), ("x", x.data)]:
        y.astype("<i4").tofile(folder / key)


def save_preds(p, method, df):
    f = p / (method + ".tsv.gz")
    assert df.id.is_unique and df.label.notna().all()
    assert np.array_equal(df.id, rd(p / "meta.tsv.gz", usecols=["id"]).id)
    write(df, f)
