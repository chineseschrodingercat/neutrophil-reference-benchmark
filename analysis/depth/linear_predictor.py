"""Sparse CellTypist decisions on genes present in the query."""

import numpy as np
from scipy.special import expit


def exact_shared_predict(counts, names, umi, qc, model, return_decision=False):
    features = list(model.classifier.features)
    lookup = {g: i for i, g in enumerate(features)}
    rows = np.asarray([i for i, g in enumerate(names) if g in lookup])
    cols = np.asarray([lookup[names[i]] for i in rows])
    assert len(rows) > 0
    q = np.flatnonzero(qc)
    x = counts[rows][:, q].T.tocsr().astype(float)
    x = x.multiply((1e4 / umi[q])[:, None]).tocsr()
    np.log1p(x.data, out=x.data)
    # Sparse zeros still contribute after centering. Add their offset once per class.
    means = model.scaler.mean_[cols] if model.scaler.with_mean else np.zeros(len(cols))
    scales = model.scaler.scale_[cols]
    base = -means / scales
    coef = model.classifier.coef_[:, cols]
    x.data = np.minimum((x.data - means[x.indices]) / scales[x.indices], 10) - base[x.indices]
    dec = np.asarray(x @ coef.T) + base @ coef.T + model.classifier.intercept_
    winner = np.argmax(dec, axis=1)
    lab = np.asarray(model.classifier.classes_)[winner]
    prob = expit(dec[np.arange(len(winner)), winner])
    return (lab, prob, dec) if return_decision else (lab, prob)
