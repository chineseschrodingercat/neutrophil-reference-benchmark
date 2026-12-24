"""Apply frozen identity rules and CellTypist models without using functional data."""

import gc
import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

ROOT = Path(__file__).resolve().parent
MARKER_DIR = ROOT.parent / "markers"
sys.path.insert(0, str(MARKER_DIR))
from celltypist.models import Model
from linear_predictor import exact_shared_predict
from marker_rule import ANCHORS, CANDIDATES, candidate
from panels import MARKERS, NEUT_LABELS, marker_hits


def hashes():
    for r in json.loads((ROOT / "frozen_input_hashes.json").read_text()):
        assert hashlib.sha256((ROOT.parent / r["file"]).read_bytes()).hexdigest() == r["sha256"], r


def summarize_counts(x, names):
    x.sum_duplicates()
    x.eliminate_zeros()
    umi = np.asarray(x.sum(axis=0)).ravel().astype(np.int64)
    n = np.diff(x.indptr)
    mt = np.asarray(x[np.char.startswith(names.astype(str), "MT-")].sum(axis=0)).ravel()
    pct = np.divide(mt * 100.0, umi, out=np.zeros(len(umi)), where=umi > 0)
    return umi, n, pct, (umi >= 300) & (n >= 200) & (pct <= 20)


def annotate(x, names, frame, models):
    umi, n, pct, qc = summarize_counts(x, names)
    d = frame.copy()
    d["umi"] = umi
    d["detected_genes"] = n
    d["mt_pct"] = pct
    d["qc_pass_at_depth"] = qc
    mapping = {g: [i] for i, g in enumerate(names)}
    for name, panel in MARKERS.items():
        d[("neut" if name == "neutrophil" else name) + "_hits"] = marker_hits(x, mapping, panel)
    for g in ANCHORS:
        d["hit_" + g] = marker_hits(x, mapping, (g,))
    d["M4_anchor_identity"] = candidate(d, next(s for s in CANDIDATES if s[0] == "M4_anchor"))
    d["M4_anchor_accepted"] = d.M4_anchor_identity & qc
    for label, model in models.items():
        labels = np.full(x.shape[1], "QC_fail", dtype=object)
        conf = np.full(x.shape[1], np.nan)
        if qc.any():
            labels[qc], conf[qc] = exact_shared_predict(x, list(names), umi, qc, model)
        d[label + "_label"] = labels
        d[label + "_confidence"] = conf
        d[label + "_accepted"] = qc & np.isin(labels, list(NEUT_LABELS))
    return d


if __name__ == "__main__":
    hashes()
    models = {
        "CellTypist_Low": Model.load(
            (MARKER_DIR / "reference_model/Immune_All_Low.pkl").as_posix()
        ),
        "CellTypist_High": Model.load(
            (ROOT.parent / "markers/reference_model/Immune_All_High.pkl").as_posix()
        ),
    }
    dest = ROOT / "annotations"
    dest.mkdir(exist_ok=True)
    samples = json.loads((ROOT / "sample_manifest.json").read_text())
    rows = []
    for s in samples:
        gsm = s["GSM"]
        p = ROOT / "prepared" / gsm
        if not (p / "counts.npz").exists():
            continue
        title = s["title"]
        donor = title.split("_")[1] if s["study"] == "GSE188288" else gsm
        prep = (
            title.split("_")[0]
            if s["study"] == "GSE188288"
            else ("PMN_healthy" if "healthy" in title else "PMN_tumor_burden")
        )
        x = sparse.load_npz(p / "counts.npz").tocsc()
        names = pd.read_csv(p / "genes.tsv", sep="\t").gene.astype(str).to_numpy()
        f = pd.read_csv(p / "cells.tsv.gz", sep="\t")
        f["GSM"] = gsm
        f["study"] = s["study"]
        f["donor"] = donor
        f["preparation"] = prep
        assert len(set(names) & set(MARKERS["neutrophil"])) == 10, (
            gsm,
            "identity marker feature mapping incomplete",
        )
        assert len(set(names) & set(models["CellTypist_Low"].classifier.features)) >= 5000, (
            gsm,
            "reference feature overlap insufficient",
        )
        for fraction in [1.0, 0.5, 0.25]:
            out = dest / (gsm + "_depth" + str(fraction) + ".tsv.gz")
            st = time.time()
            if out.exists():
                d = pd.read_csv(out, sep="\t")
            else:
                if fraction == 1.0:
                    xx = x
                else:
                    seed = 120918 + int(
                        hashlib.sha256((gsm + str(fraction)).encode()).hexdigest()[:8], 16
                    )
                    rng = np.random.default_rng(seed)
                    xx = x.copy()
                    xx.data = rng.binomial(xx.data.astype(np.int64), fraction).astype(np.int32)
                    xx.eliminate_zeros()
                d = annotate(xx, names, f, models)
                d["molecule_fraction"] = fraction
                d.to_csv(out, sep="\t", index=False)
                if fraction != 1.0:
                    del xx
            qc = d.qc_pass_at_depth.to_numpy()
            original = f.frozen_qc_pass.to_numpy()
            for method in ["M4_anchor", "CellTypist_Low", "CellTypist_High"]:
                a = d[method + "_accepted"].to_numpy()
                rows.append(
                    {
                        "study": s["study"],
                        "GSM": gsm,
                        "donor": donor,
                        "preparation": prep,
                        "fraction": fraction,
                        "method": method,
                        "candidate_barcodes": len(d),
                        "original_qc": int(original.sum()),
                        "qc_at_depth": int(qc.sum()),
                        "accepted": int(a.sum()),
                        "accepted_among_original_qc": int((a & original).sum()),
                        "conditional_recovery": float(a[qc].mean()) if qc.any() else None,
                        "unconditional_recovery_original_qc": float(a[original].mean())
                        if original.any()
                        else None,
                    }
                )
            pd.DataFrame(rows).to_csv(
                ROOT / "method_recovery_by_library_depth.tsv", sep="\t", index=False
            )
            print(
                gsm,
                prep,
                fraction,
                "qc",
                qc.sum(),
                "accepted",
                [(m, int(d[m + "_accepted"].sum())) for m in models]
                + [("M4", int(d.M4_anchor_accepted.sum()))],
                "seconds",
                round(time.time() - st, 1),
                flush=True,
            )
        del x
        gc.collect()
    hashes()
