"""Trace ABC sorted profiles to public identifiers and raw counts. No identity reassignment."""

import gzip

import numpy as np
import pandas as pd
from paths import STUDY_DIR, C, O, data, idx, markers, rd, save, targets, write

p = STUDY_DIR / "abc_atlas"
x, g, m = data("Abc")
a = rd(C / "Abc/labels.tsv.gz")
assert np.array_equal(a.barcode, m.barcode) and a.barcode.is_unique and a.primary.all()
keys = pd.Index(a.barcode)
lists = []
for path in sorted(p.glob("GSM*.gz")):
    with gzip.open(path, "rt") as f:
        for line in f:
            key = line.strip()
            if not key:
                continue
            lists.append((key, path.name, key.split("_")[0], key.split("_")[1]))
labels = pd.DataFrame(lists, columns=["barcode", "source_file", "sort_subtype", "donor_alias"])
assert labels.barcode.is_unique and len(labels) == 9328
ref = labels.set_index("barcode").reindex(keys)
assert ref.source_file.notna().sum() == 5714
for col in ["sort_subtype", "donor_alias", "source_file"]:
    v = ref[col].notna().to_numpy()
    assert np.array_equal(ref[col].to_numpy()[v], a[col].to_numpy()[v])
seen = set()
with gzip.open(p / "GSE149938_umi_matrix.csv.gz", "rt") as stream:
    genes0 = stream.readline().strip().split(",")
    # pandas in the original CSV import resolved 20 repeated headers as .1 before symbol merging.
    raw = np.asarray(genes0)
    second = np.flatnonzero(pd.Index(raw).duplicated(keep="first"))
    assert len(second) == 20 and np.array_equal(np.flatnonzero(raw != g), second)
    assert all(g[i] == raw[i] + ".1" for i in second)
    assert not set(raw[second]) & set(markers + ["NKG7", "GNLY", "PRF1", "KLRD1"])
    write(
        pd.DataFrame(dict(raw=raw[second], imported=g[second], column_zero_based=second)),
        O / "ABC_header_disambiguation.tsv",
    )
    for line in stream:
        k, body = line.rstrip().split(",", 1)
        assert k in keys and k not in seen
        seen.add(k)
        j = keys.get_loc(k)
        cells = np.fromstring(body, sep=",", dtype=np.int32)
        assert len(cells) == len(g) and np.array_equal(cells, x[j].toarray().ravel()), k
assert len(seen) == len(a) == 7643
bcs = rd(p / "GSE149938_barcodes_for_B_NK_Mo_Neu.txt.gz", header=None, names=["bar", "sequence"])
assert bcs.bar.is_unique and bcs.sequence.is_unique
s = labels[labels.source_file == "GSM4793030_NK.txt.gz"].copy()
s[["sort", "alias", "L", "bar"]] = s.barcode.str.split("_", expand=True)
assert (s["alias"] == s.donor_alias).all() and (s["sort"] == s.sort_subtype).all()
assert not s.duplicated(["alias", "L", "bar"]).any() and s.bar.isin(bcs.bar).all()
s["linked"] = s.barcode.isin(seen)
s["bar_number"] = s.bar.str.replace("bar", "", regex=False).astype(int)
s["source"] = np.where(s["alias"].str.contains("BM"), "BM", "PB")
s = s[s["sort"].isin(["kineNK", "toxiNK"])].copy()
s["typed"] = s.barcode.isin(a.loc[a.physical_truth == "negative", "barcode"])
assert (s.linked == s.typed).all()
z = a.loc[(a.sort_subtype.isin(["kineNK", "toxiNK", "matureN"]))].copy()
assert len(z) == 333 and z.loc[z.sort_subtype != "matureN", "physical_truth"].eq("negative").all()
z["source"] = np.where(z.donor_alias.str.contains("BM"), "BM", "PB")
z["sr"] = z.SingleR_pruned_frozen_QC == "Neutrophils"
z["singlet"] = z.scDblFinder_class.eq("singlet")
z["doublet"] = z.scDblFinder_class.eq("doublet")
z["sr_singlet"] = z.sr & z.singlet
z["sr_unknown"] = z.SingleR_pruned_frozen_QC.eq("unknown")
z["both_detected"] = (z.neut_hits > 0) & (z.NK_hits > 0)
z["both_multi"] = (z.neut_hits >= 2) & (z.NK_hits >= 2)
z["anchor_detected"] = (
    z[["hit_FCGR3B", "hit_CSF3R", "hit_CXCR2", "hit_CEACAM8", "hit_LTF"]].sum(axis=1) > 0
)
z["four_plus_anchor"] = (z.neut_hits >= 4) & z.anchor_detected
z["L"] = z.barcode.str.split("_").str[2]
z["bar"] = z.barcode.str.split("_").str[3]
nk_panel = ["NKG7", "GNLY", "PRF1", "KLRD1"]
xx = x[z.index, :]
for col, panel in [("neut", markers), ("nk", nk_panel)]:
    y = xx[:, idx(g, panel)]
    assert np.array_equal(np.diff(y.indptr), z["NK_hits" if col == "nk" else "neut_hits"])
    z[col + "_per10k"] = y.sum(1).A1 * 10000 / z.umi
for method in [
    "SR_Blueprint_100",
    "SR_Blueprint_50",
    "SR_Blueprint_25",
    "SR_BlueprintMatched_100",
    "SR_SinhaMatched_100",
    "CT_Sinha1593_100",
    "CT_SinhaFine_100",
    "CT_Low_50",
    "CT_Low_25",
    "CT_Sinha_25",
]:
    q = rd(C / "Abc" / (method + ".tsv.gz"))
    assert q.id.equals(a.id)
    z[method] = q["pruned" if method.startswith("SR") else "label"].loc[z.index].isin(targets)
assert z.sr.equals(z.SR_Blueprint_100)
new = ["Seurat_call", "scANVI_call", "ScType_call", "SCN_call"]
z["all_five"] = z[new + ["sr"]].all(axis=1)
count_cols = (
    [
        "sr",
        "sr_unknown",
        "singlet",
        "sr_singlet",
        "doublet",
        "both_detected",
        "both_multi",
        "anchor_detected",
        "four_plus_anchor",
        "M4_anchor_identity",
        "CellTypist_Low_identity",
        "CellTypist_High_identity",
        "CTref_call",
        "all_five",
    ]
    + new
    + [i for i in z if i.startswith(("SR_", "CT_"))]
)
median_cols = ["umi", "n_genes", "NK_hits", "neut_hits", "nk_per10k", "neut_per10k"]
write(
    z[
        ["barcode", "source", "donor_alias", "sort_subtype", "L", "bar", "scDblFinder_class"]
        + count_cols
        + median_cols
    ],
    O / "ABC_profiles.tsv",
)


def summary(cols):
    results = []
    for names, d in z.groupby(cols):
        row = dict(zip(cols, names))
        row.update(
            n=len(d),
            aliases=d.donor_alias.nunique(),
            **{c: int(d[c].sum()) for c in count_cols},
            **{c + "_median": float(d[c].median()) for c in median_cols},
        )
        results.append(row)
    return pd.DataFrame(results)


u = summary(["source", "sort_subtype"])
v = summary(["source", "sort_subtype", "donor_alias"])
write(u, O / "ABC_origin.tsv")
write(v, O / "ABC_alias.tsv")
s = s.join(
    z.set_index("barcode")[["sr", "singlet", "both_multi", "umi", "n_genes", "all_five"]],
    on="barcode",
)
for col in ["sr", "singlet", "both_multi", "all_five"]:
    s[col] = s[col].astype("boolean").astype("Int64")
w = s.groupby(["source", "alias", "sort", "L"], as_index=False).agg(
    n_listed=("barcode", "size"),
    n_linked=("linked", "sum"),
    n_sr=("sr", "sum"),
    n_both=("both_multi", "sum"),
    n_all_five=("all_five", "sum"),
    first_bar=("bar_number", "min"),
    last_bar=("bar_number", "max"),
    median_umi=("umi", "median"),
)
w["shared_L_with_other_subtype"] = w.groupby(["alias", "L"]).n_linked.transform(
    lambda x: (x > 0).sum() > 1
)
write(w, O / "ABC_L_barcodes.tsv")
a2 = s.groupby(["source", "alias", "sort"], as_index=False).agg(
    n_listed=("barcode", "size"), n_linked=("linked", "sum"), n_sr=("sr", "sum")
)
write(a2, O / "ABC_linkage.tsv")
raw = s[s.linked].groupby(["source", "sort"]).size()
assert raw.loc[("BM", "kineNK")] == 58 and raw.loc[("PB", "kineNK")] == 98
assert (z.loc[z.sort_subtype != "matureN", "sr"]).sum() == 64
assert z.loc[(z.source == "BM") & (z.sort_subtype == "kineNK"), "sr"].sum() == 55
write(
    s[["barcode", "alias", "sort", "L", "bar_number", "linked", "sr"]].sort_values(
        ["alias", "L", "bar_number"]
    ),
    O / "ABC_positions.tsv",
)
# Transcript-level summaries retain the two panels and each marker individually.
out = []
for (source, k), d in z.groupby(["source", "sort_subtype"]):
    for gene in markers + nk_panel:
        col = x[d.index, :][:, idx(g, [gene])].toarray().ravel()
        out.append(
            dict(
                source=source,
                sort=k,
                gene=gene,
                n=len(d),
                nonzero=int((col > 0).sum()),
                detected_pct=100 * (col > 0).mean(),
                median_per10k=np.median(1e4 * col / d.umi),
            )
        )
write(pd.DataFrame(out), O / "ABC_marker_summary.tsv")
save(
    O / "ABC_checks.json",
    dict(
        expression_rows=len(seen),
        genes=len(g),
        source_unique_symbols=len(set(raw)),
        disambiguated_headers=len(second),
        raw_matrix_exact=True,
        listed_rows=len(labels),
        exact_list_matches=5714,
        unmatched_expression=1929,
        unmatched_sorted_keys=3614,
        unique_alias_L_bar=True,
        mature_NK_linked=int(s.linked.sum()),
        NK_listed=len(s),
        barcodes_supported=True,
        physical_plate_coordinates_available=False,
    ),
)
print(
    u[
        [
            "source",
            "sort_subtype",
            "n",
            "sr",
            "sr_unknown",
            "singlet",
            "sr_singlet",
            "doublet",
            "both_detected",
            "both_multi",
            "four_plus_anchor",
            "all_five",
            "SR_Blueprint_25",
            "SR_BlueprintMatched_100",
            "SR_SinhaMatched_100",
            "umi_median",
            "neut_hits_median",
            "NK_hits_median",
        ]
    ].to_string(index=False)
)
print(
    v[["donor_alias", "n", "sort_subtype", "sr", "both_multi", "sr_singlet"]].to_string(index=False)
)
