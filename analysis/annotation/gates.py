"""ADT-only classification. No model outputs or RNA counts are read."""

import sys
from datetime import datetime, timezone

import numpy as np
import pandas as pd
from common import H, W, data_dirs, jwrite, rd, write
from sklearn.mixture import GaussianMixture


def fit(v):
    raw = np.array(v)
    z = np.log1p(raw).reshape(-1, 1)
    H = np.zeros(len(z), bool)
    L = raw <= 1
    q = dict(n=len(v), separable=False)
    if len(v) < 20 or len(np.unique(z)) < 2:
        return H, L, q
    model = lambda k: GaussianMixture(
        k, n_init=5, max_iter=300, reg_covar=1e-4, random_state=140918
    ).fit(z)
    g1, g2 = model(1), model(2)
    mu = g2.means_.ravel()
    lo, hi = np.argsort(mu)
    sd = np.sqrt(g2.covariances_.ravel())
    wt = g2.weights_.min()
    gain = g1.bic(z) - g2.bic(z)
    sep = mu[hi] - mu[lo]
    ss = sep / np.sqrt((sd[lo] ** 2 + sd[hi] ** 2) / 2)
    ok = bool(
        g1.converged_
        and g2.converged_
        and gain >= 10
        and sep >= 1
        and ss >= 2
        and wt >= 0.001
        and wt * len(v) >= 10
    )
    if ok:
        post = g2.predict_proba(z)[:, hi]
        H = (post >= 0.95) & (raw >= 10)
        L = post <= 0.05
    q.update(separable=ok, BIC=gain, mu_low=mu[lo], mu_high=mu[hi], sep=ss, min_weight=wt)
    return H, L, q


def typ(p, n):
    assert not (p & n).any()
    return np.where(p, "positive", np.where(n, "negative", "unknown"))


def liu(d, rows, lib):
    iso = ["IgG1Kiso", "IgG2aKiso", "IgG2bKiso", "ratIgG2bKiso"]
    b = d[iso].max(axis=1).to_numpy()
    ret = {}
    for m in (3, 2, 4):
        H = {k: (v >= 10) & (v >= m * (b + 1)) for k in d.columns for v in [d[k].to_numpy()]}
        L = {k: d[k].to_numpy() <= b + 1 for k in d.columns}
        if m == 3:
            for key in d:
                rows.append(
                    dict(
                        sample=lib,
                        gene=key,
                        n=len(d),
                        high=qty(H[key]),
                        low=qty(L[key]),
                        positive_counts=qty(d[key].to_numpy() > 0),
                        median=np.median(d[key]),
                        p99=np.quantile(d[key], 0.99),
                    )
                )
        comp = ["CD193", "CD3", "CD19", "CD56", "CD14", "HLA-DR"]
        clean = np.logical_and.reduce([L[k] for k in comp])
        pos = H["CD66b"] & (H["CD15"] | H["CD16"]) & clean
        neg = (
            L["CD66b"]
            & L["CD15"]
            & (H["CD3"] | H["CD19"] | H["CD56"] | (H["CD14"] & H["HLA-DR"]) | H["CD193"])
        )
        ret["primary" if m == 3 else "iso" + str(m)] = typ(pos, neg)
        if m == 3:
            ret["strict"] = typ(pos & H["CD15"], neg)
            ret["mixed"] = H["CD66b"] & np.logical_or.reduce([H[k] for k in comp])
            ret["dual"] = H["CD66b"] & (H["CD15"] | H["CD16"])
            ret["cd66b_high"] = H["CD66b"]
            ret["cd15_high"] = H["CD15"]
            ret["isotype_max"] = b
    return pd.DataFrame(ret, index=d.index)


def qty(z):
    return int(np.count_nonzero(z))


def kaiser(d, sample, rows):
    H = {}
    L = {}
    for k in ["CD3", "CD4", "CD19", "CD14", "CD56", "CD15", "CD16", "CD10", "CD41"]:
        H[k], L[k], q = fit(d[k].to_numpy())
        rows.append(dict(sample=sample, gene=k, high=qty(H[k]), low=qty(L[k]), **q))
    comp = ["CD3", "CD14", "CD19", "CD56"]
    clean = np.logical_and.reduce([L[k] for k in comp])
    dual = H["CD15"] & (H["CD16"] | H["CD10"])
    pos = dual & clean
    neg = L["CD15"] & (H["CD4"] | H["CD3"] | H["CD19"] | H["CD56"])
    return pd.DataFrame(
        dict(
            primary=typ(pos, neg),
            strict=typ(pos & H["CD16"], neg),
            no_platelet=typ(pos & ~H["CD41"], neg & ~H["CD41"]),
            mixed=H["CD15"] & np.logical_or.reduce([H[k] for k in comp]),
            dual=dual,
            cd15_high=H["CD15"],
            cd16_high=H["CD16"],
        ),
        index=d.index,
    )


def main(p):
    rows = []
    a = rd(p / "adt.tsv.gz").set_index("id")
    keys = rd(p / "meta.tsv.gz", usecols=["id", "sample", "subject"]).set_index("id")
    assert a.index.is_unique and keys.index.equals(a.index)
    if p.name.startswith("Liu"):
        ref = liu(a, rows, p.name)
    else:
        pool = kaiser(a, p.name, rows)
        ref = pd.concat([kaiser(a.loc[z.index], sm, rows) for sm, z in keys.groupby("sample")]).loc[
            a.index
        ]
        ref["library"] = pool.primary
    ref = keys.join(ref, validate="one_to_one")
    assert ref.primary.notna().all()
    write(ref.reset_index(), p / "reference.tsv.gz")
    write(pd.DataFrame(rows), p / "adt_checks.tsv")
    inv = ref.groupby(["subject", "sample", "primary"]).size().unstack(fill_value=0)
    write(inv.reset_index(), p / "reference_counts.tsv")
    print(
        p.name,
        ref.groupby("primary")
        .agg(n=("subject", "size"), subjects=("subject", "nunique"), samples=("sample", "nunique"))
        .to_dict(),
        flush=True,
    )
    jwrite(
        p / "gate_lock.json",
        dict(
            utc=datetime.now(timezone.utc).isoformat(),
            script=H(W / "gates.py"),
            rules=H(W / "PROTOCOL.md"),
            adt=H(p / "adt.tsv.gz"),
            assignments=H(p / "reference.tsv.gz"),
        ),
    )


if __name__ == "__main__":
    for p in data_dirs(sys.argv[1:]):
        if not (p / "gate_lock.json").exists():
            main(p)
