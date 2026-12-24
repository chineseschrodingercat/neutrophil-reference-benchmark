"""Explanatory, post-comparison diagnostics; never change reference or prediction labels."""

import json
from pathlib import Path

import pandas as pd

P = Path(__file__).resolve().parent
T = P / "tables"
labels = []
m4 = []
conf = []
for dataset in ["kwok", "plaque"]:
    for f in sorted((P / "rna").glob(dataset + "__*.tsv.gz")):
        d = pd.read_csv(f, sep="\t", low_memory=False)
        r = pd.read_csv(
            P / "references" / f.name, sep="\t", usecols=["barcode", "protein_reference"]
        )
        d = d.merge(r, on="barcode", validate="one_to_one")
        d = d[(d.protein_reference == "positive") & d.frozen_QC].copy()
        sid = f.name.replace(".tsv.gz", "")
        if len(d) == 0:
            continue
        anchor = d[["hit_FCGR3B", "hit_CSF3R", "hit_CXCR2", "hit_CEACAM8", "hit_LTF"]].sum(axis=1)
        tests = {
            "fewer_than_4_neut_markers": d.neut_hits < 4,
            "no_anchor": anchor < 1,
            "monocyte_panel_ge2": d.monocyte_hits >= 2,
            "T_panel_ge2": d.T_hits >= 2,
            "NK_panel_ge2": d.NK_hits >= 2,
            "B_panel_ge2": d.B_hits >= 2,
            "epithelial_panel_ge2": d.epithelial_hits >= 2,
            "erythroid_panel_ge2": d.erythroid_hits >= 2,
        }
        for reason, flag in tests.items():
            m4.append(
                dict(
                    dataset=dataset,
                    sample=sid,
                    reason=reason,
                    protein_positive_QC=len(d),
                    count=int(flag.sum()),
                    overlap_allowed=True,
                )
            )
        for method in ["CellTypist_Low", "CellTypist_High"]:
            for label, n in d[method + "_label"].value_counts().items():
                labels.append(
                    dict(dataset=dataset, sample=sid, method=method, label=label, n=int(n))
                )
            missed = d[~d[method + "_identity"]]
            conf.append(
                dict(
                    dataset=dataset,
                    sample=sid,
                    method=method,
                    protein_positive_QC=len(d),
                    missed=len(missed),
                    missed_winner_probability_ge_0p9=int(
                        (missed[method + "_confidence"] >= 0.9).sum()
                    ),
                    missed_winner_probability_median=missed[method + "_confidence"].median(),
                )
            )
pd.DataFrame(labels).to_csv(T / "protein_positive_CellTypist_labels.tsv", sep="\t", index=False)
pd.DataFrame(m4).to_csv(T / "M4_positive_loss_reasons.tsv", sep="\t", index=False)
pd.DataFrame(conf).to_csv(T / "CellTypist_missed_positive_confidence.tsv", sep="\t", index=False)
(P / "audit/post_comparison_diagnostic_scope.json").write_text(
    json.dumps(
        {
            "purpose": "Explain already observed losses; not new confirmatory endpoints",
            "label_changes": 0,
            "threshold_tuning": False,
            "winner_probability": "native one-vs-rest score, not a calibrated correctness probability",
            "M4_reasons": "overlap allowed; sums can exceed unique missed cells",
            "confidence_threshold_0p9": "descriptive diagnostic only; not an acceptance filter",
        },
        indent=2,
    )
    + "\n"
)
print("LOSS_DIAGNOSTICS_SAVED")
