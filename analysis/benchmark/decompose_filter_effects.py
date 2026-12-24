"""Post-comparison algebraic decomposition; no new pipeline is selected or substituted."""

import json
from pathlib import Path

import pandas as pd

P = Path(__file__).resolve().parent
S = P.parent / "studies"
T = P / "tables"
rows = []
reason = []
for f in sorted((P / "rna").glob("kwok__*.tsv.gz")):
    d = pd.read_csv(
        f,
        sep="\t",
        usecols=[
            "barcode",
            "sample",
            "donor",
            "umi",
            "detected_genes",
            "mt_pct",
            "frozen_QC",
            "alternative_QC",
        ],
    )
    s = pd.read_csv(P / "R_results" / f.name.replace(".tsv.gz", "") / "SingleR.tsv.gz", sep="\t")
    r = pd.read_csv(P / "references" / f.name, sep="\t", usecols=["barcode", "protein_reference"])
    d = d.merge(s, on="barcode", validate="one_to_one").merge(
        r, on="barcode", validate="one_to_one"
    )
    sid = d["sample"].iloc[0]
    fixed = (d.SingleR_pruned_provided_cell_set == "Neutrophils").to_numpy()
    allfrac = 100 * fixed.mean()
    for dom in ["frozen_QC", "alternative_QC"]:
        q = d[dom].to_numpy(bool)
        fixedfrac = 100 * fixed[q].mean()
        nativefrac = 100 * (d.loc[q, "SingleR_pruned_" + dom] == "Neutrophils").mean()
        rows.append(
            dict(
                sample=sid,
                donor=d.donor.iloc[0],
                domain=dom,
                source_provided_fraction=allfrac,
                fixed_label_postQC_fraction=fixedfrac,
                native_postQC_fraction=nativefrac,
                cell_selection_component_pp=fixedfrac - allfrac,
                pruning_component_pp=nativefrac - fixedfrac,
                total_change_pp=nativefrac - allfrac,
            )
        )
    for label in ["positive", "negative", "unknown"]:
        z = d[d.protein_reference == label]
        lo = z.detected_genes < 100
        hi = z.detected_genes > 2500
        mt = z.mt_pct >= 10
        reason.append(
            dict(
                sample=sid,
                reference=label,
                n=len(z),
                passes_alternative=int(z.alternative_QC.sum()),
                genes_lt100=int(lo.sum()),
                genes_gt2500=int(hi.sum()),
                mito_ge10=int(mt.sum()),
                exclusive_loss_due_upper_bound=int((hi & ~lo & ~mt).sum()),
                first_fail_low_genes=int(lo.sum()),
                first_fail_upper_genes=int((~lo & hi).sum()),
                first_fail_mito=int((~lo & ~hi & mt).sum()),
            )
        )
d = pd.DataFrame(rows)
d.to_csv(T / "Kwok_filter_pruning_decomposition.tsv", sep="\t", index=False)
pd.DataFrame(reason).to_csv(T / "Kwok_protein_QC_failure_reasons.tsv", sep="\t", index=False)
pairs = pd.read_csv(S / "audit/kwok_acute_recovery_pairs.tsv", sep="\t")
out = []
for _, p in pairs.iterrows():
    for dom in ["frozen_QC", "alternative_QC"]:
        a = d[(d["sample"] == p.acute_id) & (d.domain == dom)].iloc[0]
        b = d[(d["sample"] == p.recovery_id) & (d.domain == dom)].iloc[0]
        out.append(
            dict(
                patient=p.patient_id,
                domain=dom,
                source_provided_paired_change_pp=b.source_provided_fraction
                - a.source_provided_fraction,
                fixed_label_postQC_paired_change_pp=b.fixed_label_postQC_fraction
                - a.fixed_label_postQC_fraction,
                native_postQC_paired_change_pp=b.native_postQC_fraction - a.native_postQC_fraction,
                selection_change_component_pp=b.cell_selection_component_pp
                - a.cell_selection_component_pp,
                pruning_change_component_pp=b.pruning_component_pp - a.pruning_component_pp,
            )
        )
pd.DataFrame(out).to_csv(T / "Kwok_paired_filter_pruning_decomposition.tsv", sep="\t", index=False)
(P / "audit/decomposition_scope.json").write_text(
    json.dumps(
        {
            "stage": "post-comparison explanatory algebra",
            "new_RNA_labels_generated": False,
            "main_QC_rules_changed": False,
            "classifications": "Keep source-provided SingleR-pruned labels fixed for a QC-selection counterfactual; compare with native query-specific pruning",
            "clinical_causal_claim": False,
        },
        indent=2,
    )
    + "\n"
)
print("DECOMPOSITION_SAVED")
