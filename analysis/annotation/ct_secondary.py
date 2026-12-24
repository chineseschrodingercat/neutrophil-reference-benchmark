import pickle
import sys

import anndata as ad
import celltypist
import numpy as np
import pandas as pd
import sklearn
from common import D, H, W, X, data_dirs, genes, rd, rowindex, save_preds, seed
from scipy import sparse
from scipy.special import expit

features = (X / "hvgs.txt").read_text().splitlines()
out = W / "models/SinhaCT.pkl"
print("Versions", celltypist.__version__, sklearn.__version__, H(W / "CT_SECONDARY.md"))


def matrix(p):
    x = sparse.load_npz(p / "rna.npz")
    j = rowindex(genes(p), features)
    a = x[j].T.tocsr().astype(float)
    m = rd(p / "meta.tsv.gz")
    a = a.multiply((1e4 / np.maximum(1, m.umi.to_numpy()))[:, None]).tocsr()
    np.log1p(a.data, out=a.data)
    return a, m, x


if not out.exists():
    a, m, x = matrix(D / "Training")
    assert len(m) == 17926 and len(features) == 2000 and np.array_equal(x.sum(0).A1, m.umi)
    model = celltypist.train(
        a,
        labels=m["group"].to_numpy(),
        genes=np.array(features),
        check_expression=False,
        C=1.0,
        solver="lbfgs",
        max_iter=500,
        n_jobs=1,
        random_state=seed,
        date="2026-12-24",
        source="Sinha 14330795 / 31562957",
        details="Sinha reference fit",
    )
    assert "Neutrophil" in model.classifier.classes_
    print("Iterations", model.classifier.n_iter_, flush=True)
    with out.open("wb") as g:
        pickle.dump(model, g)
    del a, m, x
else:
    with out.open("rb") as g:
        model = pickle.load(g)
for p in data_dirs(sys.argv[1:]):
    if (p / "CTref.tsv.gz").exists():
        continue
    a, m, x = matrix(p)
    j = rowindex(features, list(model.classifier.features))
    xx = a[:, j].tocsr()
    nz = np.diff(xx.indptr) > 0
    offset = -model.scaler.mean_ / model.scaler.scale_
    xx.data = (
        np.minimum((xx.data - model.scaler.mean_[xx.indices]) / model.scaler.scale_[xx.indices], 10)
        - offset[xx.indices]
    )
    coeff = model.classifier.coef_
    scores = xx @ coeff.T + offset @ coeff.T + model.classifier.intercept_
    labels = model.classifier.classes_[scores.argmax(axis=1)].astype(object)
    target = expit(scores[:, list(model.classifier.classes_).index("Neutrophil")])
    labels[~nz] = "no_signal"
    ids = np.where(nz)[0][:64]
    y = x[:, ids].T.astype(float).multiply((1e4 / np.asarray(m.umi)[ids])[:, None]).tocsr()
    np.log1p(y.data, out=y.data)
    pred = celltypist.annotate(
        ad.AnnData(y, var=pd.DataFrame(index=genes(p))), model=model, majority_voting=False
    )
    assert (pred.predicted_labels.iloc[:, 0].astype(str).to_numpy() == labels[ids]).all()
    res = pd.DataFrame(
        dict(
            id=m.id,
            label=labels,
            score=expit(scores.max(axis=1)),
            neut_score=target,
            rejected=~nz,
            call=labels == "Neutrophil",
        )
    )
    save_preds(p, "CTref", res)
    print("PASS", p.name, len(m), res.call.sum(), flush=True)
    del a, m, x, xx
