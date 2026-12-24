import hashlib
import json
from math import comb
from pathlib import Path

import numpy as np
import pandas as pd

P = Path(__file__).resolve().parent
S = P / "figure_inputs/sources"
O = P / "results/statistical_check"
O.mkdir(parents=True, exist_ok=True)
plan = P / "figure_inputs/STATISTICAL_ANNOTATION_PLAN.md"
rows = []
units = []


def sign_test(values):
    a = np.asarray(values, float)
    a = a[np.isfinite(a)]
    pos = int((a > 1e-12).sum())
    neg = int((a < -1e-12).sum())
    n = pos + neg
    p = min(1.0, 2 * sum(comb(n, k) for k in range(min(pos, neg) + 1)) / 2**n) if n else 1.0
    return dict(
        n_units=len(a),
        n_non_tied=n,
        n_positive=pos,
        n_negative=neg,
        n_tied=len(a) - n,
        p_raw=p,
        mean_difference=float(a.mean()),
    )


met = pd.read_csv(S / "protein_method_metrics_by_sample.tsv", sep="\t")
z = met[(met.dataset == "kwok") & (met.domain == "frozen_QC")]
d = z.groupby(["donor", "method"], as_index=False).agg(
    recovery=("sensitivity_end_to_end", "mean"), FPR=("FPR_conditional_QC", "mean")
)
for panel, metric in [("Figure2_C", "recovery"), ("Figure2_D", "FPR")]:
    wide = d.pivot(index="donor", columns="method", values=metric)
    for other in ["CellTypist_Low", "CellTypist_High", "M4_anchor"]:
        zz = wide[["SingleR_pruned", other]].dropna()
        difference = 100 * (zz["SingleR_pruned"] - zz[other])
        tid = panel + "__SingleR_vs_" + other
        rows.append(
            dict(
                test_id=tid,
                panel=panel,
                comparison_A="SingleR_pruned",
                comparison_B=other,
                endpoint=metric,
                unit="participant",
                **sign_test(difference),
            )
        )
        for who, v in difference.items():
            units.append(dict(test_id=tid, unit=who, difference_pp=v))
pairs = pd.read_csv(S / "kwok_all_patient_pairs.tsv", sep="\t")
g = pairs[pairs.method == "SingleR_pruned"].pivot(
    index="patient", columns="domain", values="method_change_pp"
)
dif = g.alternative_QC - g.frozen_QC
tid = "Figure4_C__alternative_vs_frozen"
rows.append(
    dict(
        test_id=tid,
        panel="Figure4_C",
        comparison_A="alternative_QC",
        comparison_B="frozen_QC",
        endpoint="paired_patient_change",
        unit="patient",
        **sign_test(dif),
    )
)
for who, v in dif.items():
    units.append(dict(test_id=tid, unit=who, difference_pp=v))
assert len(rows) == 7
ranked = sorted(range(7), key=lambda i: rows[i]["p_raw"])
running = 0.0
for rank, idx in enumerate(ranked):
    running = max(running, (7 - rank) * rows[idx]["p_raw"])
    rows[idx]["p_Holm"] = min(1.0, running)
for r in rows:
    p = r["p_Holm"]
    r["annotation"] = (
        "****"
        if p < 0.0001
        else ("***" if p < 0.001 else ("**" if p < 0.01 else ("*" if p < 0.05 else "ns")))
    )
    r["test"] = "two-sided exact paired sign test"
    r["correction"] = "Holm; one family of seven comparisons"
pd.DataFrame(rows).to_csv(O / "statistical_annotations.tsv", sep="\t", index=False)
pd.DataFrame(units).to_csv(O / "statistical_annotation_unit_differences.tsv", sep="\t", index=False)
# Elementary exact-distribution checks for the actual implementation.
assert sign_test([1] * 9)["p_raw"] == 2 / 512
assert sign_test([0, 0])["p_raw"] == 1
assert sign_test([1, -1])["p_raw"] == 1
assert sign_test([1, 1, -1, 0])["n_tied"] == 1
assert all(r["p_Holm"] >= r["p_raw"] and 0 <= r["p_Holm"] <= 1 for r in rows)
(O / "statistical_annotation_audit.json").write_text(
    json.dumps(
        {
            "plan_sha256": hashlib.sha256(plan.read_bytes()).hexdigest(),
            "tests": rows,
            "unit_difference_rows": len(units),
            "all_planned_comparisons_retained": True,
            "tests_explanatory_not_pre_registered": True,
        },
        indent=2,
    )
    + "\n"
)
print(
    pd.DataFrame(rows)[
        [
            "test_id",
            "n_units",
            "n_non_tied",
            "n_positive",
            "n_negative",
            "p_raw",
            "p_Holm",
            "annotation",
        ]
    ].to_string(index=False)
)
