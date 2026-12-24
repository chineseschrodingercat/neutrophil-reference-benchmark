"""Post-comparison ontology check; preserve the frozen acceptance set as primary."""

import datetime
import json
from pathlib import Path

import pandas as pd

P = Path(__file__).resolve().parent
primary = {"Neutrophils", "Granulocytes", "Neutrophil-myeloid progenitor"}
broad = primary | {"Myelocytes", "Promyelocytes"}
spec = {
    "utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
    "status": "post-comparison semantic sensitivity, not a replacement of the frozen rule",
    "primary_labels": sorted(primary),
    "granulocytic_lineage_labels": sorted(broad),
    "rationale": "The native models contain named myelocyte and promyelocyte classes; these are lineage detections, not mature-neutrophil identifications. Do not credit monocyte calls as neutrophils.",
    "performance_rank_selection": False,
}
(P / "audit/label_semantic_sensitivity_spec.json").write_text(json.dumps(spec, indent=2) + "\n")
rows = []
for dataset in ["kwok", "plaque", "abc"]:
    for f in sorted((P / "rna").glob(dataset + "__*.tsv.gz")):
        d = pd.read_csv(f, sep="\t", low_memory=False)
        if dataset == "abc":
            d["truth"] = d.physical_truth
        else:
            d = d.merge(
                pd.read_csv(
                    P / "references" / f.name, sep="\t", usecols=["barcode", "protein_reference"]
                ),
                on="barcode",
                validate="one_to_one",
            )
            d["truth"] = d.protein_reference
        for truth, z in d.groupby("truth"):
            if truth == "unknown":
                continue
            for method in ["CellTypist_Low", "CellTypist_High"]:
                for scope, labset in [
                    ("frozen_acceptance", primary),
                    ("granulocytic_lineage_exploratory", broad),
                ]:
                    hit = z[method + "_label"].isin(labset) & z.frozen_QC
                    rows.append(
                        dict(
                            dataset=dataset,
                            sample=f.name.replace(".tsv.gz", ""),
                            truth=truth,
                            method=method,
                            label_scope=scope,
                            provided=len(z),
                            QC=int(z.frozen_QC.sum()),
                            called=int(hit.sum()),
                        )
                    )
d = pd.DataFrame(rows)
d.to_csv(P / "tables/CellTypist_label_scope_by_sample.tsv", sep="\t", index=False)
s = d.groupby(["dataset", "truth", "method", "label_scope"], as_index=False)[
    ["provided", "QC", "called"]
].sum()
s["recovery_or_FPR_all"] = s.called / s.provided
s["recovery_or_FPR_QC"] = s.called / s.QC
s.to_csv(P / "tables/CellTypist_label_scope_summary.tsv", sep="\t", index=False)
print(s[(s.truth.isin(["positive", "earlier_neutrophil"]))].to_string(index=False))
