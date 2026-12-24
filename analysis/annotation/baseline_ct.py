"""Use the archived models and exact shared-feature implementation, without retraining."""

import sys
from pathlib import Path

base = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(base / "markers/deps"))
sys.path.insert(0, str(base / "depth"))
import anndata
import celltypist
import numpy as np
import pandas as pd
from annotate_locked import (
    ANCHORS,
    CANDIDATES,
    MARKER_DIR,
    MARKERS,
    NEUT_LABELS,
    Model,
    candidate,
    exact_shared_predict,
    hashes,
    marker_hits,
)
from common import ARC, data_dirs, genes, rd, write
from scipy import sparse
from threadpoolctl import threadpool_limits

hashes()
print(celltypist.__version__, np.__version__, pd.__version__)
models = {
    "CTLow": Model.load((MARKER_DIR / "reference_model/Immune_All_Low.pkl").as_posix()),
    "CTHigh": Model.load((ARC / "markers/reference_model/Immune_All_High.pkl").as_posix()),
}


def run(p):
    if (p / "CTM4.tsv.gz").exists():
        return
    x = sparse.load_npz(p / "rna.npz").tocsc()
    m = rd(p / "meta.tsv.gz")
    d = m[["id"]].copy()
    g = genes(p).tolist()
    index = {k: [i] for i, k in enumerate(g)}
    for k, panel in MARKERS.items():
        d[("neut" if k == "neutrophil" else k) + "_hits"] = marker_hits(x, index, panel)
    for k in ANCHORS:
        d["hit_" + k] = marker_hits(x, index, (k,))
    d["M4"] = candidate(d, next(t for t in CANDIDATES if t[0] == "M4_anchor"))
    u = m.umi.to_numpy()
    for key, model in models.items():
        labs = np.full(len(m), "zero_counts", object)
        probs = np.full(len(m), np.nan)
        for start in range(0, len(m), 5000):
            ix = np.arange(start, min(start + 5000, len(m)))
            ok = u[ix] > 0
            if not ok.any():
                continue
            with threadpool_limits(limits=2):
                labels, conf = exact_shared_predict(x[:, ix], g, u[ix], ok, model)
            labs[ix[ok]] = labels
            probs[ix[ok]] = conf
        d[key + "_label"] = labs
        d[key + "_score"] = probs
        d[key] = np.isin(labs, list(NEUT_LABELS))
        j = np.where(u > 0)[0][:64]
        z = x[:, j].T.astype(float).multiply((10000 / u[j])[:, None]).tocsr()
        np.log1p(z.data, out=z.data)
        ad = anndata.AnnData(z, var=pd.DataFrame(index=g))
        pred = celltypist.annotate(ad, model=model, majority_voting=False)
        native = np.array(pred.predicted_labels.iloc[:, 0].astype(str))
        assert (native == labs[j]).all()
        print(
            p.name,
            key,
            "native parity",
            len(j),
            "shared",
            len(set(g) & set(model.classifier.features)),
            "calls",
            sum(d[key]),
            flush=True,
        )
    write(d, p / "CTM4.tsv.gz")


for p in data_dirs(sys.argv[1:]):
    run(p)
