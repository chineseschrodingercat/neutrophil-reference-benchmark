"""Select one identity rule using training controls only, then hash-lock it."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
CONTROL = ROOT / "control_marker_features.tsv.gz"
OUT = ROOT / "IDENTITY_RECOVERY_RULE_V1.json"
TRAIN_METRICS = ROOT / "identity_rule_training_grid.tsv"

ANCHORS = ("FCGR3B", "CSF3R", "CXCR2", "CEACAM8", "LTF")
COMPETITORS = ("T", "NK", "B", "epithelial", "erythroid")
CANDIDATES = [
    ("M2", 2, 0, 2, False),
    ("M3", 3, 0, 2, False),
    ("M3_no_mono", 3, 0, 0, False),
    ("M3_anchor", 3, 1, 2, False),
    ("M3_anchor_no_mono", 3, 1, 0, False),
    ("M4_anchor", 4, 1, 2, False),
    ("M4_anchor_no_mono", 4, 1, 0, False),
    ("M3_two_anchors", 3, 2, 2, False),
    ("M3_two_anchors_no_mono", 3, 2, 0, False),
]


def sha(p: Path):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def candidate(frame: pd.DataFrame, spec) -> np.ndarray:
    _, min_neut, min_anchor, mono_max, _ = spec
    anchor = frame[[f"hit_{g}" for g in ANCHORS]].sum(axis=1).to_numpy()
    other = np.logical_or.reduce([frame[f"{p}_hits"].to_numpy() >= 2 for p in COMPETITORS])
    mono = frame.monocyte_hits.to_numpy() > mono_max if mono_max == 0 else frame.monocyte_hits.to_numpy() >= mono_max
    return ((frame.neut_hits.to_numpy() >= min_neut) & (anchor >= min_anchor) & ~mono & ~other)


if __name__ == "__main__":
    d = pd.read_csv(CONTROL, sep="\t")
    # None of the held-out controls contributes to selection or thresholds.
    d = d[(d.partition == "train") & (d.qc_pass == 1) & (d.truth.isin(["positive", "negative"]))].copy()
    pos = d.truth == "positive"
    neg = d.truth == "negative"
    ndn = pos & d.source_label.str.contains("NDN")
    ldn = pos & d.source_label.str.contains("LDN")
    mono = neg & d.source_label.isin(["bMonocytes", "tMoMacDC"])
    rows = []
    for spec in CANDIDATES:
        a = candidate(d, spec)
        fp = int((a & neg).sum())
        fp_mono = int((a & mono).sum())
        n_neg = int(neg.sum())
        n_mono = int(mono.sum())
        sensitivity_ndn = float(a[ndn].mean())
        sensitivity_ldn = float(a[ldn].mean())
        by_patient = d[mono].assign(pred=a[mono]).groupby("donor").pred.mean()
        rows.append({"rule": spec[0], "min_neut": spec[1], "min_anchor": spec[2], "mono_max": spec[3],
                     "n_positive_NDN": int(ndn.sum()), "n_positive_LDN": int(ldn.sum()),
                     "n_negative": n_neg, "n_negative_myeloid": n_mono,
                     "sensitivity_NDN": sensitivity_ndn, "sensitivity_LDN": sensitivity_ldn,
                     "false_positive": fp, "fpr_all": fp/n_neg,
                     "false_positive_myeloid": fp_mono, "fpr_myeloid": fp_mono/n_mono,
                     "worst_patient_myeloid_fpr": float(by_patient.max()),
                     "eligible": fp/n_neg <= 0.01 and fp_mono/n_mono <= 0.02
                     and float(by_patient.max()) <= 0.05
                     and sensitivity_ndn >= 0.50 and sensitivity_ldn >= 0.50})
    grid = pd.DataFrame(rows)
    grid.to_csv(TRAIN_METRICS, sep="\t", index=False)
    eligible = grid[grid.eligible].copy()
    if len(eligible):
        eligible["min_sens"] = eligible[["sensitivity_NDN", "sensitivity_LDN"]].min(axis=1)
        chosen = eligible.sort_values(["min_sens", "fpr_myeloid", "rule"], ascending=[False, True, True]).iloc[0]
        status = "selected_with_training_control_criterion"
    else:
        chosen = None
        status = "no_rule_met_training_control_criterion"
    lock = {"status": status, "chosen_rule": str(chosen.rule) if chosen is not None else None,
            "candidate_definitions": {s[0]: {"min_neut_hits": s[1], "min_anchor_hits": s[2],
                                          "monocyte_max_hits": s[3], "other_panel_max_hits": 1} for s in CANDIDATES},
            "neutrophil_markers": ["FCGR3B", "CSF3R", "CXCR2", "CEACAM8", "FPR1", "LTF", "MPO", "ELANE", "MMP8", "MMP9"],
            "anchor_markers": list(ANCHORS), "other_competitor_panels": list(COMPETITORS),
            "training_eligibility": "negative FPR <=1% overall and <=2% author monocyte/MoMacDC, worst-patient myeloid FPR <=5%; sorted NDN and LDN sensitivity each >=50%; highest minimum sensitivity wins",
            "qc": "UMI>=300, detected_genes>=200, mitochondrial_pct<=20, same as Phase9",
            "source_features_sha256": sha(CONTROL), "training_grid_sha256": sha(TRAIN_METRICS),
            "heldout_controls_read_for_selection": False, "chang_or_s2_read_for_selection": False,
            "phase6_v2_read_for_selection": False,
            "interpretation": "post-Phase9 control-derived identity recovery sensitivity analysis, not a revision of frozen Phase9/Phase6 rules"}
    OUT.write_text(json.dumps(lock, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"status": status, "chosen_rule": lock["chosen_rule"], "grid": rows}, indent=2))
