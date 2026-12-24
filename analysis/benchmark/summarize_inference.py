"""Participant-level descriptive uncertainty; no cell-level pseudo-replication."""

import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd

P = Path(__file__).resolve().parent
T = P / "tables"
rng = np.random.default_rng(140918)
B = 10000


def ci(v):
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    if len(v) < 5:
        return np.nan, np.nan
    means = v[rng.integers(len(v), size=(B, len(v)))].mean(1)
    return tuple(np.quantile(means, [0.025, 0.975]))


m = pd.read_csv(T / "protein_method_metrics_by_sample.tsv", sep="\t")
rows = []
comparisons = []
for (dataset, domain), sub in m.groupby(["dataset", "domain"]):
    # A participant with repeat samples contributes their within-participant mean.
    donor = sub.groupby(["donor", "method"], as_index=False).agg(
        sensitivity=("sensitivity_end_to_end", "mean"), FPR=("FPR_conditional_QC", "mean")
    )
    for (method), z in donor.groupby("method"):
        for measure in ["sensitivity", "FPR"]:
            low, high = ci(z[measure])
            rows.append(
                dict(
                    dataset=dataset,
                    domain=domain,
                    method=method,
                    estimand=measure,
                    n_participants=int(z[measure].notna().sum()),
                    participant_mean=z[measure].mean(),
                    bootstrap_low=low,
                    bootstrap_high=high,
                )
            )
    for measure in ["sensitivity", "FPR"]:
        w = donor.pivot(index="donor", columns="method", values=measure)
        for a, b in itertools.combinations(w.columns, 2):
            pair = w[[a, b]].dropna()
            delta = pair[a] - pair[b]
            low, high = ci(delta)
            comparisons.append(
                dict(
                    dataset=dataset,
                    domain=domain,
                    estimand=measure,
                    method_A=a,
                    method_B=b,
                    n_participants=len(pair),
                    mean_A_minus_B=delta.mean(),
                    bootstrap_low=low,
                    bootstrap_high=high,
                    participants_A_higher=int((delta > 0).sum()),
                    participants_B_higher=int((delta < 0).sum()),
                    ties=int((delta == 0).sum()),
                )
            )
pd.DataFrame(rows).to_csv(T / "participant_bootstrap_estimates.tsv", sep="\t", index=False)
pd.DataFrame(comparisons).to_csv(
    T / "participant_paired_method_differences.tsv", sep="\t", index=False
)
pairs = pd.read_csv(T / "kwok_all_patient_pairs.tsv", sep="\t")
rows = []
for (domain, method), g in pairs.groupby(["domain", "method"]):
    for same in [False, True]:
        z = g[g.same_batch] if same else g
        lo, hi = ci(z.method_change_pp)
        rows.append(
            dict(
                domain=domain,
                method=method,
                same_batch_only=same,
                n_pairs=len(z),
                mean_change_pp=z.method_change_pp.mean(),
                bootstrap_low_pp=lo,
                bootstrap_high_pp=hi,
                all_decrease=bool((z.method_change_pp < 0).all()),
                mean_protein_adjudicated_change_pp=z.protein_adjudicated_change_pp.mean(),
                protein_lower_change_decrease_pairs=int(
                    (z.protein_positive_lower_change_pp < 0).sum()
                ),
                mean_protein_lower_change_pp=z.protein_positive_lower_change_pp.mean(),
            )
        )
pd.DataFrame(rows).to_csv(T / "paired_change_bootstrap.tsv", sep="\t", index=False)
(P / "audit/inference_settings.json").write_text(
    json.dumps(
        {
            "seed": 140918,
            "bootstrap_draws": B,
            "unit": "participant; average repeated samples before resampling; paired changes resample patients",
            "interval": "descriptive 95% percentile bootstrap, no CI for n<5",
            "reference_uncertainty": "conditional on the frozen high-confidence reference; not a confidence interval for all unadjudicated cells",
            "p_value_based_selection": False,
            "all_method_comparisons_saved": True,
        },
        indent=2,
    )
    + "\n"
)
print("INFERENCE_SAVED")
