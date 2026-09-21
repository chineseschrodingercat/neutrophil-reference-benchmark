"""GSE309368 QC and CellTypist/marker neutrophil annotation; never reads S2."""

from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import os
import sys
import tarfile
from collections import Counter, defaultdict
from pathlib import Path

import h5py
import numpy as np
from scipy import sparse
from scipy.special import expit


ROOT = Path(__file__).resolve().parent
P8 = ROOT.parent / "phase8_20260913"
TAR = P8 / "source_raw" / "GSE309368_RAW.tar"
INVENTORY = P8 / "chang_sample_inventory.tsv"
MODEL_PATH = ROOT / "reference_model" / "Immune_All_Low.pkl"
os.environ["CELLTYPIST_FOLDER"] = str(ROOT / "reference_model")
sys.path.insert(0, str(ROOT / "deps"))
from celltypist.models import Model  # noqa: E402


NEUT_LABELS = {"Neutrophils", "Granulocytes", "Neutrophil-myeloid progenitor"}
MARKERS = {
    "neutrophil": ("FCGR3B", "CSF3R", "CXCR2", "CEACAM8", "FPR1", "LTF", "MPO", "ELANE", "MMP8", "MMP9"),
    "T": ("CD3D", "CD3E", "TRAC", "IL7R", "CD8A"),
    "NK": ("NKG7", "GNLY", "PRF1", "KLRD1"),
    "B": ("MS4A1", "CD79A", "CD79B"),
    "epithelial": ("EPCAM", "KRT8", "KRT18", "KRT19"),
    "erythroid": ("HBA1", "HBA2", "HBB", "ALAS2"),
    "monocyte": ("CD14", "FCGR3A", "MS4A7"),
}
CELL_OUT = ROOT / "chang_neutrophil_annotation_cells.tsv.gz"
SAMPLE_OUT = ROOT / "chang_neutrophil_annotation_samples.tsv"
PAIR_OUT = ROOT / "chang_rna_only_pair_eligibility.tsv"
AUDIT_OUT = ROOT / "chang_rna_only_lock_audit.json"


def sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def marker_hits(counts: sparse.csc_matrix, mapping: dict[str, list[int]], symbols: tuple[str, ...]) -> np.ndarray:
    hits = np.zeros(counts.shape[1], dtype=np.uint8)
    for symbol in symbols:
        indexes = mapping.get(symbol, [])
        if indexes:
            hits += np.asarray(counts[indexes, :].sum(axis=0)).ravel() > 0
    return hits


def classify_model(counts: sparse.csc_matrix, names: list[str], umi: np.ndarray, qc: np.ndarray,
                   model: Model, checked: bool) -> tuple[np.ndarray, np.ndarray]:
    """Exact CellTypist linear predictor, sparse reformulation of its centering/clipping."""
    features = model.classifier.features
    fidx = {name: i for i, name in enumerate(features)}
    rows = np.array([i for i, name in enumerate(names) if name in fidx], dtype=np.int32)
    cols = np.array([fidx[names[i]] for i in rows], dtype=np.int32)
    mapping = sparse.csr_matrix((np.ones(len(rows), np.float64), (rows, cols)),
                                shape=(len(names), len(features)))
    qidx = np.flatnonzero(qc)
    x = (counts[:, qidx].T @ mapping).tocsr().astype(np.float64)
    x = x.multiply((1e4 / umi[qidx])[:, None]).tocsr()
    np.log1p(x.data, out=x.data)
    means = model.scaler.mean_
    scales = model.scaler.scale_
    baseline = -means / scales
    coef = model.classifier.coef_
    z = x.copy()
    z.data = np.minimum((z.data - means[z.indices]) / scales[z.indices], 10) - baseline[z.indices]
    decision = np.asarray(z @ coef.T) + baseline @ coef.T + model.classifier.intercept_
    if not checked and len(qidx):
        d = x[:min(20, len(qidx))].toarray()
        d = np.minimum((d - means) / scales, 10)
        expected = model.classifier.decision_function(d)
        error = float(np.max(np.abs(expected - decision[:len(d)])))
        if error > 1e-7:
            raise AssertionError(f"Sparse CellTypist reformulation differs: {error}")
        print("model_numeric_self_check_max_abs_error", error, flush=True)
    winner = np.argmax(decision, axis=1)
    labels = np.asarray(features, dtype=object)[:0]  # dtype anchor only
    labels = np.asarray(model.classifier.classes_, dtype=object)[winner]
    conf = expit(decision[np.arange(len(winner)), winner])
    return labels, conf


def main() -> None:
    assert sha(MODEL_PATH) == "290874d35dac039d4c9218c343fde4aac1077709b72a331ce7266f6828c36502"
    model = Model.load(MODEL_PATH.as_posix())
    with INVENTORY.open(newline="", encoding="utf-8") as f:
        inventory = {r["archive_member"]: r for r in csv.DictReader(f, delimiter="\t")}
    assert len(inventory) == 34
    fields = ("GSM", "donor", "compartment", "barcode", "umi", "detected_features", "mitochondrial_percent",
              "qc_pass", "model_label", "model_confidence", "neut_marker_hits", "T_marker_hits",
              "NK_marker_hits", "B_marker_hits", "epithelial_marker_hits", "erythroid_marker_hits",
              "monocyte_marker_hits", "neutrophil_accepted", "exclusion_reason")
    samples = []
    seen = set()
    checked = False
    with tarfile.open(TAR, "r") as tar, gzip.open(CELL_OUT, "wt", newline="", encoding="utf-8", compresslevel=6) as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(fields)
        for member in tar:
            if member.name not in inventory:
                continue
            assert member.name not in seen
            seen.add(member.name)
            meta = inventory[member.name]
            with h5py.File(io.BytesIO(tar.extractfile(member).read()), "r") as h5:
                mat = h5["matrix"]
                shape = tuple(map(int, mat["shape"][:]))
                counts = sparse.csc_matrix((mat["data"][:], mat["indices"][:], mat["indptr"][:]), shape=shape)
                names = [x.decode() for x in mat["features/name"][:]]
                barcodes = [x.decode() for x in mat["barcodes"][:]]
                assert len(barcodes) == 10000 and shape == (len(names), len(barcodes))
                mapping = defaultdict(list)
                for i, name in enumerate(names):
                    mapping[name].append(i)
                umi = np.asarray(counts.sum(axis=0)).ravel().astype(np.int64)
                detected = np.diff(counts.indptr)
                mt_rows = [i for i, name in enumerate(names) if name.startswith("MT-")]
                mt = np.asarray(counts[mt_rows, :].sum(axis=0)).ravel()
                mtpct = np.divide(100 * mt, umi, out=np.zeros(len(umi), dtype=float), where=umi > 0)
                reason = np.full(len(umi), "", dtype=object)
                reason[umi < 300] = "low_umi"
                mask = (reason == "") & (detected < 200)
                reason[mask] = "low_detected_features"
                mask = (reason == "") & (mtpct > 20)
                reason[mask] = "high_mitochondrial_fraction"
                qc = reason == ""
                labels, conf = classify_model(counts, names, umi, qc, model, checked)
                checked = True
                full_labels = np.full(len(umi), "", dtype=object)
                full_conf = np.full(len(umi), np.nan)
                full_labels[qc] = labels
                full_conf[qc] = conf
                hits = {key: marker_hits(counts, mapping, symbols) for key, symbols in MARKERS.items()}
                mask = qc & ~np.isin(full_labels, list(NEUT_LABELS))
                reason[mask] = "model_other_lineage"
                mask = (reason == "") & (full_conf < 0.5)
                reason[mask] = "model_low_confidence"
                mask = (reason == "") & (hits["neutrophil"] < 2)
                reason[mask] = "insufficient_neutrophil_markers"
                competitor = np.zeros(len(umi), dtype=bool)
                for key in ("T", "NK", "B", "epithelial", "erythroid", "monocyte"):
                    competitor |= hits[key] >= 2
                mask = (reason == "") & competitor
                reason[mask] = "competing_lineage_markers"
                accepted = reason == ""
                counter = Counter(reason)
                for i in range(len(umi)):
                    writer.writerow((meta["GSM"], meta["donor_or_patient"], meta["compartment"], barcodes[i],
                                     int(umi[i]), int(detected[i]), f"{mtpct[i]:.6f}", int(qc[i]), full_labels[i],
                                     f"{full_conf[i]:.6f}" if qc[i] else "", *(int(hits[key][i]) for key in MARKERS),
                                     int(accepted[i]), reason[i]))
                samples.append({"GSM": meta["GSM"], "donor": meta["donor_or_patient"],
                                "compartment": meta["compartment"], "n_supplied": len(umi),
                                "n_qc_pass": int(qc.sum()), "n_neutrophil_accepted": int(accepted.sum()),
                                "descriptive_eligible_ge20": int(accepted.sum() >= 20),
                                "functional_eligible_ge50": int(accepted.sum() >= 50),
                                "mixture_side_eligible_ge100": int(accepted.sum() >= 100),
                                **{f"excluded_{k}": int(v) for k, v in counter.items() if k},
                                "model_label_counts_qc": json.dumps(Counter(labels), ensure_ascii=False, sort_keys=True),
                                "neut_marker_2plus_qc": int((qc & (hits["neutrophil"] >= 2)).sum()),
                                "competitor_marker_2plus_qc": int((qc & competitor).sum())})
            print(meta["GSM"], meta["donor_or_patient"], meta["compartment"], "qc", int(qc.sum()), "neut", int(accepted.sum()), flush=True)
    assert seen == set(inventory)
    reason_columns = ["excluded_low_umi", "excluded_low_detected_features", "excluded_high_mitochondrial_fraction",
                      "excluded_model_other_lineage", "excluded_model_low_confidence",
                      "excluded_insufficient_neutrophil_markers", "excluded_competing_lineage_markers"]
    out_fields = ["GSM", "donor", "compartment", "n_supplied", "n_qc_pass", "n_neutrophil_accepted",
                  *reason_columns, "descriptive_eligible_ge20", "functional_eligible_ge50", "mixture_side_eligible_ge100",
                  "neut_marker_2plus_qc", "competitor_marker_2plus_qc", "model_label_counts_qc"]
    with SAMPLE_OUT.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=out_fields, delimiter="\t")
        w.writeheader()
        for r in samples:
            assert r["n_neutrophil_accepted"] + sum(r.get(c, 0) for c in reason_columns) == r["n_supplied"]
            w.writerow({c: r.get(c, 0) for c in out_fields})
    by_donor = defaultdict(dict)
    for r in samples:
        by_donor[r["donor"]][r["compartment"]] = r
    pair_fields = ["donor", "cohort", "HD_GSM", "HD_neut", "LD_GSM", "LD_neut", "T_GSM", "T_neut",
                   "HD_LD_descriptive_pair_ge20", "HD_LD_performance_pair_ge100", "HD_LD_function_pair_ge50",
                   "HD_LD_T_triple_ge50"]
    pair_rows = []
    for donor in sorted(by_donor):
        d = by_donor[donor]
        hd, ld, t = (d.get(c, {}) for c in ("HD", "LD", "T"))
        n_hd, n_ld, n_t = (int(x.get("n_neutrophil_accepted", 0)) for x in (hd, ld, t))
        pair_rows.append({"donor": donor, "cohort": "healthy" if donor.startswith("HD") else "OCSCC",
                          "HD_GSM": hd.get("GSM", ""), "HD_neut": n_hd, "LD_GSM": ld.get("GSM", ""), "LD_neut": n_ld,
                          "T_GSM": t.get("GSM", ""), "T_neut": n_t,
                          "HD_LD_descriptive_pair_ge20": int(n_hd >= 20 and n_ld >= 20),
                          "HD_LD_performance_pair_ge100": int(n_hd >= 100 and n_ld >= 100),
                          "HD_LD_function_pair_ge50": int(n_hd >= 50 and n_ld >= 50),
                          "HD_LD_T_triple_ge50": int(n_hd >= 50 and n_ld >= 50 and n_t >= 50)})
    with PAIR_OUT.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=pair_fields, delimiter="\t")
        w.writeheader()
        w.writerows(pair_rows)
    audit = {"source_tar_sha256": sha(TAR), "model_sha256": sha(MODEL_PATH),
             "rule_sha256": sha(ROOT / "PHASE9_RNA_ONLY_LOCK_V1.md"), "n_gsm": len(samples),
             "n_barcodes": sum(r["n_supplied"] for r in samples), "n_qc_pass": sum(r["n_qc_pass"] for r in samples),
             "n_neutrophil_accepted": sum(r["n_neutrophil_accepted"] for r in samples),
             "pair_counts": {key: sum(r[key] for r in pair_rows) for key in pair_fields if key.endswith(("ge20", "ge50", "ge100"))},
             "rna_only_files": {p.name: sha(p) for p in (CELL_OUT, SAMPLE_OUT, PAIR_OUT)},
             "s2_read": False}
    AUDIT_OUT.write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(audit, indent=2), flush=True)


if __name__ == "__main__":
    main()
