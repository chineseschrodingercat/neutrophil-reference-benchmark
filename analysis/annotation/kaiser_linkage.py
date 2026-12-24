"""Compare verified author object and independent raw reconstruction without recoding labels."""

import json

import numpy as np
import pandas as pd
from common import D, O, W, X, jwrite, rd, rowindex, write
from scipy import sparse

a = X / "kaiser_author/object"
m = rd(a / "metadata.tsv")


def get_assay(name):
    b = (a / (name + "_barcodes.txt")).read_text().splitlines()
    g = (a / (name + "_features.txt")).read_text().splitlines()
    ar = [np.fromfile(a / (name + "." + k), dtype="<i4") for k in ["x", "i", "p"]]
    y = sparse.csc_matrix(tuple(ar), shape=(len(g), len(b)))
    assert len(set(b)) == len(b)
    y.eliminate_zeros()
    return y, pd.Index(g), pd.Index(b)


def unique_R(g):
    reserved = set(g)
    seen = set()
    result = []
    for v in g:
        if v not in seen:
            new = v
        else:
            i = 1
            while v + "." + str(i) in reserved:
                i += 1
            new = v + "." + str(i)
            reserved.add(new)
        result.append(new.replace("_", "-"))
        seen.add(v)
    return np.asarray(result)


assert not m.archived_id.duplicated().any()
rna, rnames, keys = get_assay("RNA")
assert rnames.is_unique
meta = m.archived_id.str.extract(r"^sepsis([12])_([ACGT]{16}-1)(?:_\d+)?$")
m["lib"] = meta[0]
m["barcode"] = meta[1]
print("Frame", len(m), m.lib.value_counts(dropna=False).to_dict(), list(m.columns), flush=True)
print("RNA", rna.shape, rnames[:4].tolist())
summaries = []
alltags = []
ident = []
out = {}
map0 = json.loads((X / "kaiser_tag_map.json").read_text())
for lib in ["1", "2"]:
    p = X / f"kaiser{lib}"
    z = m.loc[m.lib == lib].copy()
    assert len(z) > 0 and z.barcode.is_unique
    ref = rd(p / "demux.tsv").set_index("barcode")
    q = rd(p / "qc.tsv").set_index("barcode")
    ab = rd(p / "antibodies.tsv").set_index("barcode")
    x = sparse.load_npz(p / "raw.npz")
    idx = q.index.get_indexer(z.barcode)
    assert (idx >= 0).all()
    col = rowindex(keys, z.archived_id)
    genes0 = unique_R((p / "genes.txt").read_text().splitlines())
    r = rnames.get_indexer(genes0)
    print(lib, "gene coverage", sum(r >= 0), len(r), "missing", list(genes0[r < 0])[:12])
    assert pd.Index(genes0).is_unique
    orig = x[:, idx]
    store = rna[:, col]
    origsum = orig.sum(axis=0).A1
    storesum = store.sum(axis=0).A1
    delta = (orig[r >= 0] - store[r[r >= 0]]).tocsc()
    delta.eliminate_zeros()
    extra = store[~rnames.isin(genes0)].sum(axis=0).A1
    missed = orig[r < 0].sum(axis=0).A1
    equal = (np.diff(delta.indptr) == 0) & (extra == 0) & (missed == 0)
    cells = ref.loc[z.barcode]
    tags = "sepsis" + lib + "_" + cells.tag.astype(str).to_numpy()
    labels = {}
    for f in (
        "library",
        "HTO_classification",
        "hash.ID",
        "HTO_maxID",
        "sample",
        "patient",
        "orig.ident",
    ):
        if f not in z:
            continue
        vals = z[f].fillna("").astype(str)
        vals = vals.str.replace(r"^HAB([0-9]+)$", r"sepsis" + lib + r"_HAB\1", regex=True)
        if vals.isin(map0).any():
            labels[f] = vals.to_numpy()
            print(f, len(z), sum(vals.isin(map0)), int(sum(vals.to_numpy() == tags)))
    print(
        lib,
        "counts perfect",
        sum(equal),
        "of",
        len(z),
        "extra",
        int(sum(extra)),
        "missing",
        int(sum(missed)),
        "nnz",
        delta.nnz,
    )
    assert labels
    main = next(
        k for k in ("library", "HTO_classification", "hash.ID", "sample", "patient") if k in labels
    )
    author = labels[main]
    assert set(author) <= set(map0)
    assert all(map0[k] == v for k, v in zip(author, z.condition))
    assert z["HTO_classification.global"].eq("Singlet").all()
    assert all(
        (labels[colname] == author).all()
        for colname in ["library", "HTO_classification", "hash.ID", "HTO_maxID"]
    )
    assert np.array_equal(z.nCount_RNA.to_numpy(), origsum)
    assert np.array_equal(z.nFeature_RNA.to_numpy(), q.loc[z.barcode, "genes"].to_numpy())
    linked = rd(D / ("KaiserRecon" + lib) / "meta.tsv.gz").set_index("barcode").loc[z.barcode]
    raw_ng = q.loc[z.barcode, "genes"].to_numpy()
    n_change = int(np.sum(linked.n_genes.to_numpy() != raw_ng))
    mt = q.loc[z.barcode, "mt"].to_numpy()
    assert np.allclose(100 * mt / origsum, z["percent.mt"])
    p0 = (origsum >= 300) & (raw_ng >= 200) & (5 * mt <= origsum)
    a0 = (raw_ng >= 100) & (raw_ng <= 2500) & (10 * mt < origsum)
    qc_change = int(np.sum((linked.primary.to_numpy() != p0) | (linked.alt.to_numpy() != a0)))
    print(
        "Genes changed after duplicate symbol collapse",
        n_change,
        "QC eligibility changed",
        qc_change,
    )
    frame = pd.DataFrame(
        dict(
            lib=lib,
            barcode=z.barcode.to_numpy(),
            author_id=z.archived_id.to_numpy(),
            sample=author,
            reconstructed=tags,
            n_count_orig=origsum,
            n_count_obj=storesum,
            same_counts=equal,
            same_tag=tags == author,
            demux=cells["class"].to_numpy(),
        )
    )
    for assay in ["HTO", "ABA", "ADT", "CITE"]:
        if not (a / (assay + ".x")).exists():
            continue
        value, h, bc = get_assay(assay)
        if not z.archived_id.isin(bc).all():
            continue
        keep = h[h.isin(ab.columns)]
        if not len(keep):
            continue
        f0 = value[rowindex(h, keep)][:, rowindex(bc, z.archived_id)].T.toarray()
        f1 = ab.loc[z.barcode, keep].to_numpy()
        frame[assay + "_match"] = (f0 == f1).all(1)
        print(
            assay,
            "markers",
            len(keep),
            "matching cells",
            sum(frame[assay + "_match"]),
            "mismatched features",
            list(keep[(f0 != f1).any(0)]),
        )
        active = [c for c in keep if assay != "HTO" or "sepsis" + lib + "_" + c in map0]
        live = keep.get_indexer(active)
        inactive = keep.get_indexer(keep.difference(active))
        assert (f0[:, live] == f1[:, live]).all()
        out[lib + "_" + assay] = {
            "features": keep.tolist(),
            "all_equal": int(frame[assay + "_match"].sum()),
            "cells": len(frame),
            "active_channels": active,
            "active_match_n": int((f0[:, live] == f1[:, live]).all(axis=1).sum()),
            "unmapped_channels_raw_umis": int(f1[:, inactive].sum()),
            "unmapped_channels_object_umis": int(f0[:, inactive].sum()),
        }
    rawset = set(ref[ref["class"] == "Singlet"].index)
    summaries.append(
        dict(
            library=lib,
            author_n=len(z),
            reconstruction_n=len(rawset),
            intersection=len(rawset & set(z.barcode)),
            same_sample=int((author == tags).sum()),
            exact_counts=int(equal.sum()),
            tags=len(set(author)),
            sample_column=main,
            genes=len(r),
            mapped=int(sum(r >= 0)),
            extra_exp=int(sum(extra)),
            missing_exp=int(sum(missed)),
            delta_nnz=int(delta.nnz),
            duplicated_gene_difference=n_change,
            qc_change=qc_change,
        )
    )
    for tag in sorted(k for k in map0 if k.startswith("sepsis" + lib + "_")):
        alltags.append(
            dict(
                library=lib,
                tag=tag,
                group=map0[tag],
                n_author=sum(author == tag),
                n_demux=int(((ref["class"] == "Singlet") & (ref.tag == tag.split("_")[-1])).sum()),
                n_match=sum((tags == tag) & (author == tag)),
            )
        )
    ident.append(frame)
    write(frame[["barcode", "sample"]], p / "author_map.tsv")
write(pd.concat(ident), W / "audit/kaiser_cell_links.tsv.gz")
write(pd.DataFrame(alltags), O / "kaiser_author_tags.tsv")
write(pd.DataFrame(summaries), O / "kaiser_author_counts.tsv")
assert m.loc[m.lib.isna(), "condition"].eq("thrombus").all()
ok = all(
    t["author_n"]
    == t["reconstruction_n"]
    == t["intersection"]
    == t["same_sample"]
    == t["exact_counts"]
    for t in summaries
)
jwrite(
    W / "audit/kaiser_author_match.json",
    dict(
        total_object=len(m),
        retained=sum(t["author_n"] for t in summaries),
        outside_both=int(m.lib.isna().sum()),
        author_and_reconstruction_identical=ok,
        summary=summaries,
        antibody_comparison=out,
    ),
)
print("Exact identity across cells, tags, RNA", ok)
