import json
from pathlib import Path

import numpy as np
import pandas as pd

P = Path(__file__).resolve().parent
T = P / "tables"
rows = []
for f in sorted((P / "rna").glob("hatje__*.tsv.gz")):
    d = pd.read_csv(f, sep="\t")
    neu = (d.celltype2 == "neutrophil").to_numpy()
    other = (d.celltype2 != "neutrophil").to_numpy()
    for domain in ["provided_cell_set", "frozen_QC", "alternative_QC"]:
        qc = d[domain].to_numpy(bool)
        rows.append(
            dict(
                sample=d["sample"].iloc[0],
                donor=d.donor.iloc[0],
                technology=d.technology.iloc[0],
                tissue=d.tissue.iloc[0],
                domain=domain,
                source_neutrophils=int(neu.sum()),
                source_other=int(other.sum()),
                source_neutrophils_retained=int((neu & qc).sum()),
                source_other_retained=int((other & qc).sum()),
                source_neutrophil_retention=(neu & qc).sum() / neu.sum() if neu.any() else np.nan,
                source_other_retention=(other & qc).sum() / other.sum() if other.any() else np.nan,
                source_neutrophil_median_genes=d.loc[neu, "detected_genes"].median(),
                source_other_median_genes=d.loc[other, "detected_genes"].median(),
            )
        )
pd.DataFrame(rows).to_csv(T / "hatje_source_label_QC_decomposition.tsv", sep="\t", index=False)
f = pd.read_csv(T / "hatje_sample_errors.tsv", sep="\t")
cols = ["sample", "donor", "technology", "tissue", "denominator", "method"]
w = (
    f[f.domain.isin(["provided_cell_set", "frozen_QC"])]
    .pivot(index=cols, columns="domain", values="absolute_error_pp")
    .reset_index()
)
w["QC_error_change_pp"] = w.frozen_QC - w.provided_cell_set
w.to_csv(T / "hatje_QC_error_change.tsv", sep="\t", index=False)
m = pd.read_csv(T / "protein_method_metrics_by_sample.tsv", sep="\t")
z = (
    m[m.method == "SingleR_pruned"]
    .groupby(["dataset", "domain"], as_index=False)
    .agg(
        positive=("reference_positive", "sum"),
        negative=("reference_negative", "sum"),
        positive_retained=("reference_positive_retained", "sum"),
        negative_retained=("reference_negative_retained", "sum"),
        provided=("n_provided", "sum"),
        qc=("n_qc", "sum"),
    )
)
z["positive_retention"] = z.positive_retained / z.positive
z["negative_retention"] = z.negative_retained / z.negative
z.to_csv(T / "protein_QC_retention.tsv", sep="\t", index=False)
a = pd.read_csv(T / "abc_by_donor_subtype.tsv", sep="\t")
neg = a[(a.physical_truth == "negative") & (a.domain == "frozen_QC")].copy()
neg["negative_group"] = np.where(
    neg.subtype.isin(["kineNK", "toxiNK"]), "NK_sorted", "B_T_monocyte_sorted"
)
s = neg.groupby(["negative_group", "method"], as_index=False).agg(
    n=("provided", "sum"), false_positive=("called", "sum"), rejected=("rejected", "sum")
)
s["FPR"] = s.false_positive / s.n
s.to_csv(T / "abc_negative_lineage_error.tsv", sep="\t", index=False)
# Preserve every discordant physical-control cell and inspect without changing its sort label.
bad = []
for f in sorted((P / "rna").glob("abc__*.tsv.gz")):
    base = f.name.replace(".tsv.gz", "")
    rp = P / "R_results" / base / "SingleR.tsv.gz"
    dp = P / "R_results" / base / "scDblFinder.tsv.gz"
    if not rp.exists():
        continue
    d = pd.read_csv(f, sep="\t").merge(
        pd.read_csv(rp, sep="\t"), on="barcode", validate="one_to_one"
    )
    if dp.exists():
        d = d.merge(pd.read_csv(dp, sep="\t"), on="barcode", validate="one_to_one")
    bad.append(d[(d.physical_truth == "negative") & (d.SingleR_pruned_frozen_QC == "Neutrophils")])
bad = pd.concat(bad, ignore_index=True)
bad.to_csv(T / "abc_sort_discordant_cells_full.tsv.gz", sep="\t", index=False)
summary = {
    "ABC_SingleR_sort_discordant_cells": len(bad),
    "NK_sorted_discordant": int(bad.sort_subtype.isin(["kineNK", "toxiNK"]).sum()),
    "competing_NK_panel_ge2": int((bad.NK_hits >= 2).sum()),
    "source_label_overrides": 0,
    "retuned_rules": 0,
    "scDblFinder_class_counts": bad.scDblFinder_class.value_counts().to_dict()
    if "scDblFinder_class" in bad
    else None,
}
(P / "audit/key_diagnostics.json").write_text(json.dumps(summary, indent=2) + "\n")
print("DIAGNOSTICS_SAVED")
