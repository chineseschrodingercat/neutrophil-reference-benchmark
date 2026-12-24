"""ADT-only adjudication. No RNA matrix, prediction, author identity or outcome inputs."""

import hashlib
import json
import os
from pathlib import Path

for k in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"]:
    os.environ[k] = "2"
import numpy as np
import pandas as pd
from scipy import io
from sklearn.mixture import GaussianMixture
from threadpoolctl import threadpool_limits

P = Path(__file__).resolve().parent
S = P.parent / "studies"
O = P / "references"
O.mkdir(exist_ok=True)
SEED = 140918


def write_json(o, p):
    p.write_text(json.dumps(o, indent=2, default=str) + "\n", encoding="utf-8")


def marker_state(v, sample, marker):
    z = np.log1p(v).reshape(-1, 1)
    g1 = GaussianMixture(1, n_init=5, max_iter=300, random_state=SEED, reg_covar=1e-4)
    g2 = GaussianMixture(2, n_init=5, max_iter=300, random_state=SEED, reg_covar=1e-4)
    with threadpool_limits(limits=2):
        g1.fit(z)
        g2.fit(z)
    order = np.argsort(g2.means_.ravel())
    lo, hi = order
    mu = g2.means_.ravel()
    sd = np.sqrt(g2.covariances_.ravel())
    weight = g2.weights_
    gain = g1.bic(z) - g2.bic(z)
    sep = mu[hi] - mu[lo]
    stdsep = sep / np.sqrt((sd[lo] ** 2 + sd[hi] ** 2) / 2)
    ok = bool(
        g1.converged_
        and g2.converged_
        and gain >= 10
        and sep >= 1
        and stdsep >= 2
        and weight.min() >= 0.001
        and weight.min() * len(v) >= 10
    )
    state = np.full(len(v), "uncertain", dtype=object)
    prob = g2.predict_proba(z)[:, hi]
    if ok:
        state[prob <= 0.05] = "low"
        state[(prob >= 0.95) & (v >= 10)] = "high"
    else:
        state[v <= 1] = "low"
    return (
        state,
        prob,
        dict(
            sample=sample,
            marker=marker,
            n=len(v),
            separable=ok,
            BIC_improvement=float(gain),
            low_mean=float(mu[lo]),
            high_mean=float(mu[hi]),
            low_sd=float(sd[lo]),
            high_sd=float(sd[hi]),
            high_weight=float(weight[hi]),
            standardized_separation=float(stdsep),
            high=int((state == "high").sum()),
            low=int((state == "low").sum()),
            uncertain=int((state == "uncertain").sum()),
        ),
    )


def classify_kwok():
    k = S / "kwok"
    pre = "Kwok-et-al_2023_BD-Rhapsody_whole-blood_"
    sid = pd.read_csv(
        k / (pre + "cell-metadata.tsv"), sep="\t", usecols=["sample_id"]
    ).sample_id.to_numpy()
    bc = (k / (pre + "ADT-counts_barcodes.tsv")).read_text().splitlines()
    genes = [
        g.replace("-abseq", "")
        for g in (k / (pre + "ADT-counts_features.tsv")).read_text().splitlines()
    ]
    x = io.mmread(k / (pre + "ADT-counts.mtx")).T.toarray()
    assert x.shape == (len(sid), len(genes)) and len(bc) == len(sid)
    markers = [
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
    ]
    fits = []
    allrows = []
    for s in sorted(set(sid)):
        take = np.flatnonzero(sid == s)
        counts = pd.DataFrame(x[take], columns=genes)
        d = pd.DataFrame({"barcode": np.asarray(bc)[take], "sample": s, "dataset": "kwok"})
        states = {}
        for marker in markers:
            st, pr, fit = marker_state(counts[marker].to_numpy(), s, marker)
            states[marker] = st
            fits.append(fit)
            d["ADT_" + marker] = counts[marker].values
            d["state_" + marker] = st
            d["p_high_" + marker] = pr
        H = lambda m: states[m] == "high"
        L = lambda m: states[m] == "low"
        positive = (
            H("CD15")
            & (H("CD16") | H("CD10") | H("CD11b"))
            & np.logical_and.reduce([L(g) for g in ["CD14", "HLADR", "CD19", "CD56", "CD8"]])
        )
        negative = L("CD15") & (
            H("CD4") | H("CD8") | H("CD19") | H("CD56") | (H("CD14") & H("HLADR"))
        )
        assert not (positive & negative).any()
        mixed = H("CD15") & np.logical_or.reduce([H(g) for g in ["HLADR", "CD19", "CD56", "CD8"]])
        d["protein_reference"] = np.where(
            positive, "positive", np.where(negative, "negative", "unknown")
        )
        d["mixed_lineage_flag"] = mixed
        d["ADT_total"] = counts.sum(axis=1).values
        d.to_csv(O / f"kwok__{s}.tsv.gz", sep="\t", index=False)
        allrows.append(
            dict(
                dataset="kwok",
                sample=s,
                n=len(d),
                positive=int(positive.sum()),
                negative=int(negative.sum()),
                unknown=int((~(positive | negative)).sum()),
                mixed=int(mixed.sum()),
            )
        )
        print("PROTEIN_REFERENCE", s, "complete", flush=True)
    pd.DataFrame(fits).to_csv(O / "kwok_marker_fits.tsv", sep="\t", index=False)
    return allrows


def classify_plaque():
    inventory = pd.read_csv(S / "audit/atherosclerosis_sample_inventory.tsv", sep="\t")
    rows = []
    for _, r in inventory[inventory.ADT_features > 0].iterrows():
        c = pd.read_csv(S / "audit" / f"{r.gsm}_ADT_counts.tsv.gz", sep="\t", index_col=0)
        iso = [g for g in c if g.startswith("IsoCtrl")]
        assert len(iso) == 9
        c = c.rename(columns={"HLA-DR": "HLADR"})
        b = c[iso].max(axis=1).to_numpy()
        d = pd.DataFrame(
            {"barcode": c.index, "sample": r.gsm, "dataset": "plaque", "isotype_max": b}
        )
        states = {}
        markers = ["CD66b", "CD15", "CD16", "CD193", "CD3", "CD19", "CD56", "CD14", "HLADR"]
        for g in markers:
            v = c[g].to_numpy()
            st = np.full(len(c), "uncertain", object)
            st[v <= b + 1] = "low"
            st[(v >= 10) & (v >= 3 * (b + 1))] = "high"
            states[g] = st
            d["ADT_" + g] = v
            d["state_" + g] = st
        H = lambda m: states[m] == "high"
        L = lambda m: states[m] == "low"
        positive = (
            H("CD66b")
            & (H("CD15") | H("CD16"))
            & np.logical_and.reduce(
                [L(g) for g in ["CD193", "CD3", "CD19", "CD56", "CD14", "HLADR"]]
            )
        )
        negative = (
            L("CD66b")
            & L("CD15")
            & (H("CD3") | H("CD19") | H("CD56") | (H("CD14") & H("HLADR")) | H("CD193"))
        )
        assert not (positive & negative).any()
        mixed = H("CD66b") & np.logical_or.reduce(
            [H(g) for g in ["CD193", "CD3", "CD19", "CD56", "CD14", "HLADR"]]
        )
        d["protein_reference"] = np.where(
            positive, "positive", np.where(negative, "negative", "unknown")
        )
        d["mixed_lineage_flag"] = mixed
        d["ADT_total"] = c.sum(axis=1).values
        d.to_csv(O / f"plaque__{r.gsm}.tsv.gz", sep="\t", index=False)
        rows.append(
            dict(
                dataset="plaque",
                sample=r.gsm,
                n=len(d),
                positive=int(positive.sum()),
                negative=int(negative.sum()),
                unknown=int((~(positive | negative)).sum()),
                mixed=int(mixed.sum()),
            )
        )
        print("PROTEIN_REFERENCE", r.gsm, "complete", flush=True)
    return rows


if __name__ == "__main__":
    lock = {
        "protocol_sha256": hashlib.sha256((P / "ANALYSIS_PROTOCOL.md").read_bytes()).hexdigest(),
        "code_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "seed": SEED,
        "RNA_values_read": False,
        "RNA_predictions_read": False,
        "author_cell_annotations_read": False,
        "clinical_outcomes_read": False,
        "marker_thresholds_selected_against_RNA": False,
    }
    write_json(lock, O / "reference_construction_lock.json")
    rows = classify_kwok() + classify_plaque()
    f = pd.DataFrame(rows)
    f["coverage"] = (f.positive + f.negative) / f.n
    f["lower_percent"] = 100 * f.positive / f.n
    f["upper_percent"] = 100 * (f.positive + f.unknown) / f.n
    f["adjudicated_percent"] = 100 * f.positive / (f.positive + f.negative)
    f.to_csv(O / "reference_coverage.tsv", sep="\t", index=False)
    lock["reference_files_sha256"] = {
        p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(O.glob("*.tsv*"))
    }
    write_json(lock, O / "reference_construction_complete.json")
