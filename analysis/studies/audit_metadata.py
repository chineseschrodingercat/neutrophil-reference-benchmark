import gzip
import json
import sys
from pathlib import Path

import pandas as pd
import scipy.io as sio

sys.stdout.reconfigure(encoding="utf-8")
P = Path(__file__).resolve().parent
O = P / "audit"
O.mkdir(exist_ok=True)
k = P / "kwok"
prefix = "Kwok-et-al_2023_BD-Rhapsody_whole-blood_"
m = pd.read_csv(k / (prefix + "cell-metadata.tsv"), sep="\t", index_col=0)
rna = (k / (prefix + "RNA-counts_barcodes.tsv")).read_text().splitlines()
adt = (k / (prefix + "ADT-counts_barcodes.tsv")).read_text().splitlines()
protein = (k / (prefix + "ADT-counts_features.tsv")).read_text().splitlines()
mat = sio.mmread(k / (prefix + "ADT-counts.mtx")).tocsr()
summary = {
    "metadata_shape": list(m.shape),
    "RNA_barcodes": len(rna),
    "ADT_barcodes": len(adt),
    "RNA_ADT_order_equal": rna == adt,
    "metadata_order_equal": m.index.tolist() == rna,
    "metadata_index_unique": bool(m.index.is_unique),
    "RNA_metadata_set_equal": set(rna) == set(m.index),
    "ADT_shape": list(mat.shape),
    "sample_id_n": int(m.sample_id.nunique()),
    "protein_features": protein,
    "clinical_columns": [
        c
        for c in m
        if any(
            s in c.lower()
            for s in [
                "outcome",
                "death",
                "mort",
                "sofa",
                "severity",
                "srs",
                "source",
                "diagnosis",
                "sample",
                "age",
                "sex",
            ]
        )
    ],
}
rows = []
for sid, d in m.groupby("sample_id", sort=True):
    row = {
        "sample_id": sid,
        "cells": len(d),
        "RNA_UMI_median": d.nCount_RNA.median(),
        "RNA_genes_median": d.nFeature_RNA.median(),
        "ADT_UMI_median": d.nCount_ADT.median(),
    }
    for c in ["source", "diagnosis", "sex", "age", "batch", "SRSq", "SRS_comparison"]:
        vals = d[c].dropna().unique().tolist()
        row[c] = ";".join(map(str, vals))
        row[c + "_unique_n"] = len(vals)
    rows.append(row)
tab = pd.DataFrame(rows)
tab.to_csv(O / "kwok_sample_inventory.tsv", sep="\t", index=False)
summary["source_samples"] = tab.source.value_counts().to_dict()
summary["diagnosis_samples"] = tab.diagnosis.value_counts().to_dict()
summary["SRS_group_samples"] = tab.SRS_comparison.value_counts().to_dict()
# Stored source labels are recorded for availability only, not evaluated as independent truth.
(O / "kwok_schema_audit.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
print("KWOK", json.dumps(summary, ensure_ascii=False))
print(
    tab[["sample_id", "cells", "source", "diagnosis", "SRS_comparison", "batch"]].to_string(
        index=False
    )
)

# Public FACS-associated cell names, preserving only explicit donor aliases.
a = P / "abc_atlas"
rows = []
for f in sorted(a.glob("GSM*.gz")):
    for barcode in gzip.decompress(f.read_bytes()).decode().splitlines():
        parts = barcode.split("_")
        rows.append(
            {
                "barcode": barcode,
                "source_file": f.name,
                "sorted_population": f.name.split("_")[1].split(".")[0],
                "sort_subtype": parts[0],
                "donor_alias": parts[1],
            }
        )
t = pd.DataFrame(rows)
t.to_csv(O / "abc_sort_identity_map.tsv", sep="\t", index=False)
table = (
    t.groupby(["sorted_population", "sort_subtype", "donor_alias"])
    .size()
    .reset_index(name="listed_cells")
)
table.to_csv(O / "abc_sort_counts.tsv", sep="\t", index=False)
with gzip.open(a / "GSE149938_umi_matrix.csv.gz", "rt") as f:
    header = f.readline().rstrip().split(",")
    ids = [l.split(",", 1)[0] for l in f]
check = {
    "gene_columns": len(header),
    "expression_rows": len(ids),
    "unique_expression_rows": len(set(ids)),
    "sort_list_rows": len(t),
    "sort_unique_barcodes": int(t.barcode.nunique()),
    "matched": int(t.barcode.isin(ids).sum()),
    "unmatched_sort": int((~t.barcode.isin(ids)).sum()),
    "unmapped_expression": len(set(ids) - set(t.barcode)),
    "neutrophil_aliases": sorted(t.loc[t.sorted_population == "Neu", "donor_alias"].unique()),
}
(O / "abc_schema_audit.json").write_text(json.dumps(check, indent=2), encoding="utf-8")
print("ABC", json.dumps(check))
t["has_expression"] = t.barcode.isin(ids)
t.to_csv(O / "abc_sort_identity_map.tsv", sep="\t", index=False)
t.groupby(["sorted_population", "sort_subtype", "donor_alias"]).agg(
    listed_cells=("barcode", "size"), with_expression=("has_expression", "sum")
).reset_index().to_csv(O / "abc_sort_counts.tsv", sep="\t", index=False)
