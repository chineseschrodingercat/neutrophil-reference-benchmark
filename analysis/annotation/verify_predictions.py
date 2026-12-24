"""Audit frozen inputs, mapping identity, direct cross-tabulations, and original endpoints."""

import json
from datetime import datetime, timezone

import numpy as np
import pandas as pd
from common import H, O, W, data_dirs, jwrite, rd, write
from evaluate import new
from scipy.stats import mannwhitneyu
from summaries import combine

assert (
    H(W / "LIU_AMENDMENT.md")
    == json.loads((W / "audit/liu_secondary_lock.json").read_text())["hash"]
)
assert (
    H(W / "KAISER_AMENDMENT.md")
    == json.loads((W / "audit/kaiser_secondary_lock.json").read_text())["hash"]
)
assert (
    H(W / "KAISER_POOLED_EXPLORATORY.md")
    == json.loads((W / "audit/kaiser_pooled_lock.json").read_text())["sha"]
)
frames = ["Liu", "KaiserRecon", "Plaque", "Kwok", "Abc", "Hatje"]
if (O / "KaiserAuthor_links.tsv").exists():
    frames.insert(2, "KaiserAuthor")


def equal(a, b):
    assert np.allclose(a, b, atol=1e-7, rtol=1e-8, equal_nan=True), (a, b)


rec = []
n_comp = 0
n_auc = 0
key_results = []
for dataset in frames:
    metrics = combine(dataset)
    if dataset == "Hatje":
        assert metrics["mae"].notna().all()
    assert not metrics.duplicated(["sample", "method", "domain", "gate"]).any()
    assert (metrics.n >= metrics.k).all() and (metrics.k >= metrics.h + metrics.reject).all()
    assert (metrics.P + metrics.N + metrics.U == metrics.n).all()
    assert (metrics.Pk + metrics.Nk + metrics.Uk == metrics.k).all()
    assert (metrics.P >= metrics.Pk).all() and (metrics.N >= metrics.Nk).all()
    assert (metrics.tp <= metrics.Pk).all() and (metrics.fp <= metrics.Nk).all()
    assert (metrics.loc[metrics.Nk == 0, "fpr"].isna()).all()
    assert (metrics.loc[metrics.P == 0, "recovery"].isna()).all()
    for a, b, c in [("P", "N", "n"), ("Pk", "Nk", "k")]:
        name = "src" if c == "n" else "kept"
        rt = np.where(
            metrics.k * metrics[c] == 0,
            "undefined",
            np.where(
                metrics.h * metrics[c] > metrics.k * (metrics[c] - metrics[b]),
                "above",
                np.where(metrics.h * metrics[c] < metrics.k * metrics[a], "below", "inside"),
            ),
        )
        assert np.array_equal(rt, metrics[name + "_side"])
    if dataset != "Hatje":
        s = rd(O / (dataset + "_pooled.tsv")).query('subset=="all"')
        fields = ["n", "k", "h", "reject", "tp", "fp", "P", "Pk", "N", "Nk"]
        ds = metrics.groupby(["gate", "domain", "method"])[fields].sum().sort_index()
        oo = s.set_index(["gate", "domain", "method"])[fields].sort_index()
        assert ds.index.equals(oo.index)
        equal(ds.values, oo.values)
        ks = ["primary", "dualTB", "heldout", "dsb35", "pooled99"]
        key_results.append(s[(s.domain == "primary") & s.gate.isin(ks)].assign(dataset=dataset))
    for p in data_dirs([dataset]):
        with (p / "ready.json").open() as f:
            a = json.load(f)
        m = rd(p / "meta.tsv.gz")
        ids = m.id
        assert len(m) == a["n"] and ids.is_unique
        assert not m.duplicated(["sample", "barcode"]).any()
        mm = metrics[metrics.batch == p.name]
        for file, v in a["files"].items():
            assert H(p / file) == v
        sc = rd(W / "audit" / ("sctype_" + p.name + ".tsv"))
        assert sc.max_linear_check.max() < 1e-7
        for code in new + ["CTref"]:
            q = rd(p / (code + ".tsv.gz"))
            assert q.id.equals(ids) and q.id.is_unique
            assert np.array_equal(
                q["call"], q.label.isin(["Neutrophil", "Neutrophils"]) & ~q.rejected
            )
            if code != "ScType":
                assert (q.loc[~q.rejected, "score"].between(0, 1.00001)).all()
            rec.append(
                dict(
                    dataset=dataset,
                    batch=p.name,
                    method=code,
                    N=len(q),
                    called=int(q.call.sum()),
                    reject=int(q.rejected.sum()),
                    output_sha256=H(p / (code + ".tsv.gz")),
                )
            )
            for dom in ["source", "primary", "alt"]:
                ix = m.analysis & m[dom]
                rows = mm[
                    (mm.method == code)
                    & (mm.domain == dom)
                    & (mm.gate == ("flow" if dataset == "Hatje" else "primary"))
                ]
                assert (
                    rows.k.sum() == ix.sum()
                    and rows.h.sum() == (ix & q.call).sum()
                    and rows.reject.sum() == (ix & q.rejected).sum()
                )
        if dataset == "Liu" or dataset.startswith("Kaiser"):
            ref = rd(p / "reference.tsv.gz")
            sec = rd(p / "reference_secondary.tsv.gz")
            assert ref.id.equals(ids) and sec.id.equals(ids) and ref["sample"].equals(m["sample"])
            sr = rd(p / "SingleR.tsv.gz")
            assert sr.id.equals(ids)
            if dataset.startswith("Kaiser"):
                a = rd(p / "adt.tsv.gz").set_index("id")
                assert np.array_equal(a.index, ids)
                den = np.prod(1 + a.to_numpy(float), axis=1) ** 0.1
                signal = 0.5 * (
                    np.log1p(a.CD15.to_numpy() / den) + np.log1p(a.CD16.to_numpy() / den)
                )
                equal(sec.clr_combo, signal)
                rank = combine(dataset, "antigen.tsv")
                for sm, part in m.groupby("sample"):
                    ii = part.index[part.primary]
                    sel = sr.primary.iloc[ii].eq("Neutrophils").to_numpy()
                    yes = signal[ii][sel]
                    no = signal[ii][~sel]
                    if min(len(yes), len(no)) > 0:
                        stat = mannwhitneyu(yes, no, method="asymptotic").statistic / (
                            len(yes) * len(no)
                        )
                        target = rank.loc[
                            (rank["sample"] == sm)
                            & (rank.method == "SingleR")
                            & (rank.domain == "primary"),
                            "clr_combo",
                        ].item()
                        equal(stat, target)
                        n_auc += 1
            for gate in ["primary"] + (
                ["dualTB", "heldout", "dsb35"]
                if dataset == "Liu"
                else ["pooled99", "pooled95", "pooled995"]
            ):
                ref0 = (ref if gate == "primary" else sec)[gate]
                for method in new + ["CTref", "SingleR"]:
                    q = (
                        rd(p / (method + ".tsv.gz")).call.to_numpy()
                        if method != "SingleR"
                        else sr.primary.eq("Neutrophils").to_numpy()
                    )
                    ix = m.primary.to_numpy() & q
                    tab = mm[(mm.gate == gate) & (mm.method == method) & (mm.domain == "primary")]
                    assert int((ix & ref0.eq("positive")).sum()) == tab.tp.sum()
                    assert int((ix & ref0.eq("negative")).sum()) == tab.fp.sum()
                    n_comp += 1
    print(dataset, "verified", len(metrics), flush=True)
    if dataset in ("Kwok", "Plaque", "Hatje"):
        base = rd(W.parent / "quality/results/anchors.tsv")
        base = base[base.cohort == dataset.lower()]
        maps = {
            "SingleR_pruned": "SingleR",
            "SingleR_fixed_source": "SingleR_fixed",
            "SingleR_raw": "SingleR_raw",
            "M4_anchor": "M4",
            "CellTypist_Low": "CTLow",
            "CellTypist_High": "CTHigh",
        }
        t = base[base["mask"].isin(["source", "primary", "alt"])].copy()
        t["method"] = t.method.map(maps)
        t["domain"] = t["mask"]
        s = t.merge(
            metrics, on=["domain", "sample", "method"], validate="one_to_one", suffixes=("_1", "_2")
        )
        assert len(t) == len(s)
        equal(s.pct, s.rate)
        equal(s.called, s.h)
        if dataset != "Hatje":
            equal(s.tp_1, s.tp_2)
            equal(s.fp_1, s.fp_2)
master = pd.DataFrame(rec)
author = json.loads((W / "audit/kaiser_author_match.json").read_text())
assert (
    author["author_and_reconstruction_identical"]
    and author["retained"] == 18229
    and author["outside_both"] == 16919
)
assert len(author["summary"]) == 2 and sum(a["tags"] for a in author["summary"]) == 17
for a in author["summary"]:
    assert (
        a["intersection"]
        == a["same_sample"]
        == a["exact_counts"]
        == a["author_n"]
        == a["reconstruction_n"]
    )
    assert a["qc_change"] == a["delta_nnz"] == 0 and a["genes"] == a["mapped"] == 36601
    for kind in ("HTO", "ABA"):
        b = author["antibody_comparison"][a["library"] + "_" + kind]
        assert b["active_match_n"] == a["author_n"] and len(b["active_channels"]) == (
            a["tags"] if kind == "HTO" else 10
        )
assert (
    len(master) == 60
    and (master.groupby("method").N.sum() == 907870).all()
    and (master.groupby("method").batch.nunique() == 12).all()
)
assert master[master.method == "Seurat"].N.sum() == 629185 + 260456 + 18229 + (
    master[(master.dataset == "KaiserAuthor") & (master.method == "Seurat")].N.sum()
)
write(master, W / "audit/prediction_checks.tsv")
pooled = pd.concat(key_results, ignore_index=True)
pick = [
    "dataset",
    "gate",
    "method",
    "units",
    "samples",
    "n",
    "k",
    "P",
    "N",
    "U",
    "Pk",
    "Nk",
    "valid_P_subjects",
    "valid_N_subjects",
    "tp",
    "fp",
    "recovery",
    "conditional",
    "fpr",
    "reject_pos",
    "reject_neg",
    "h",
    "reject",
    "call_pct",
]
pooled[pick].to_csv(
    O / "core_comparisons.csv", index=False, encoding="utf-8-sig", float_format="%.8g"
)
jwrite(
    W / "audit/verification.json",
    dict(
        utc=datetime.now(timezone.utc).isoformat(),
        checks="PASS",
        new_methods=new,
        files_verified=len(master),
        independent_recounts=n_comp,
        rank_rechecks=n_auc,
        original_reproduced_rows=75 * 6 * 3,
        processed=master.groupby(["dataset", "method"]).N.sum().unstack().to_dict(),
        kaiser_verified_samples=17,
        kaiser_verified_cells=author["retained"],
        warnings=[
            "Kaiser primary gate uninformative in the matched author frame",
            "Liu raw gate lacks admissible negative support in B3",
            "17 library-tag identities confirmed; the origin of the number 12 in the supplementary text is unresolved",
        ],
    ),
)
