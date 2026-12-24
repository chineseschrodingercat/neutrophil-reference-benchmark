"""Re-fit all Kwok markers from released integers. Count controls and failures without using RNA."""

import numpy as np
import pandas as pd
from paths import BENCHMARK_DIR, STUDY_DIR, C, O, rd, write
from scipy.io import mmread
from sklearn.mixture import GaussianMixture
from threadpoolctl import threadpool_limits


def state(v):
    z = np.log1p(v).reshape(-1, 1)
    p = dict(n_init=5, max_iter=300, random_state=140918, reg_covar=1e-4)
    a = GaussianMixture(n_components=1, **p).fit(z)
    b = GaussianMixture(n_components=2, **p).fit(z)
    l, h = np.argsort(b.means_.ravel())
    delta = b.means_.ravel()[h] - b.means_.ravel()[l]
    ok = (
        a.converged_
        and b.converged_
        and a.bic(z) - b.bic(z) >= 10
        and delta >= 1
        and delta >= 2 * np.sqrt(b.covariances_.mean())
        and min(b.weights_) >= 0.001
        and min(b.weights_) * len(v) >= 10
    )
    return bool(ok), b.predict_proba(z)[:, h]


def labels(a, theta, strict=False, drop=False):
    high = {}
    low = {}
    for marker, (v, ok, p) in a.items():
        high[marker] = ok & (v >= 10) & (p >= theta)
        low[marker] = (p <= round(1 - theta, 5)) if ok else ((v <= 1) & (not drop))
    h = high
    l = low
    pos = (
        h["CD15"]
        & (h["CD16"] if strict else h["CD16"] | h["CD10"] | h["CD11b"])
        & ~np.logical_or.reduce([~l[j] for j in ["CD14", "HLADR", "CD19", "CD56", "CD8"]])
    )
    neg = l["CD15"] & (h["CD4"] | h["CD8"] | h["CD19"] | h["CD56"] | (h["CD14"] & h["HLADR"]))
    assert not np.any(pos & neg)
    return np.where(pos, 1, np.where(neg, -1, 0))


def build():
    p = STUDY_DIR / "kwok"
    prefix = "Kwok-et-al_2023_BD-Rhapsody_whole-blood_"
    bc = np.array((p / (prefix + "ADT-counts_barcodes.tsv")).read_text().splitlines())
    gs = [
        g.replace("-abseq", "")
        for g in (p / (prefix + "ADT-counts_features.tsv")).read_text().splitlines()
    ]
    x = mmread(p / (prefix + "ADT-counts.mtx")).T.toarray()
    sid = rd(p / (prefix + "cell-metadata.tsv"), usecols=["sample_id"]).sample_id.to_numpy()
    assert len(bc) == len(sid) == 272993 and x.shape == (len(bc), len(gs))
    fit = rd(BENCHMARK_DIR / "references/kwok_marker_fits.tsv").set_index(["sample", "marker"])
    logs = []
    frames = []
    for sm in sorted(set(sid)):
        ix = np.flatnonzero(sid == sm)
        a = rd(BENCHMARK_DIR / "references" / ("kwok__" + sm + ".tsv.gz"))
        assert np.array_equal(bc[ix], a.barcode)
        d = {}
        for gene in [
            "CD15",
            "CD16",
            "CD10",
            "CD11b",
            "CD14",
            "HLADR",
            "CD19",
            "CD56",
            "CD8",
            "CD4",
            "CD64",
        ]:
            v = x[ix, gs.index(gene)]
            assert np.array_equal(v, a["ADT_" + gene])
            ok, post = state(v)
            d[gene] = (v, ok, post)
            dev = np.max(abs(post - a["p_high_" + gene].to_numpy()))
            assert ok == fit.loc[(sm, gene), "separable"], (sm, gene)
            logs.append(
                dict(sample=sm, marker=gene, n=len(ix), separable=ok, max_posterior_error=dev)
            )
        tags = pd.DataFrame(
            dict(
                sample=sm,
                barcode=a.barcode,
                original=labels(d, 0.95),
                joint15_16=labels(d, 0.95, strict=True),
                posterior90=labels(d, 0.90),
                posterior99=labels(d, 0.99),
                no_fallback=labels(d, 0.95, drop=True),
            )
        )
        assert np.array_equal(
            a.protein_reference.map({"positive": 1, "negative": -1, "unknown": 0}), tags.original
        ), sm
        frames.append(tags)
        print(sm, len(a), max(v["max_posterior_error"] for v in logs[-11:]), flush=True)
    write(pd.DataFrame(logs), O / "kwok_gate_refit.tsv")
    write(pd.concat(frames), C / "kwok_protein_only.tsv.gz")
    print("PASS", len(logs))


with threadpool_limits(limits=2):
    build()
