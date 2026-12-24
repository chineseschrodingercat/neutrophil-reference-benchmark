"""Harmonized independent-reference readouts. Does not train or change any label."""

import json
import sys

import numpy as np
import pandas as pd
from common import BENCHMARK_DIR, STUDY_DIR, H, O, data_dirs, rd, write
from scipy.stats import rankdata

anchor = ["source", "primary", "alt"]
algos = [
    "SingleR",
    "SingleR_fixed",
    "SingleR_raw",
    "M4",
    "CTLow",
    "CTHigh",
    "Seurat",
    "scANVI",
    "ScType",
    "SCN",
]
new = ["Seurat", "scANVI", "ScType", "SCN"]


def count(v):
    return int(np.count_nonzero(v))


def pct(a, b):
    return 100 * a / b if b else np.nan


def checked(p, fn, ids):
    d = rd(p / (fn + ".tsv.gz"))
    assert d.id.is_unique and np.array_equal(d.id, ids), (p, fn)
    return d


def qcmasks(m):
    out = {k: m[k].to_numpy(bool) for k in anchor}
    for cap in [5, 10, 15, 20, 25, None]:
        z = (m.umi >= 300) & (m.n_genes >= 200)
        if cap is not None:
            z &= m.mt_counts * 100 <= cap * m.umi
        out["mt" + str(cap)] = z.to_numpy(bool)
    return out


def predictions(p, m, external):
    y = {}
    rej = {}

    def add(key, call, r):
        y[key] = np.asarray(call, dtype=bool)
        rej[key] = np.asarray(r, dtype=bool)
        assert not (y[key] & rej[key]).any(), key

    for method in new:
        d = checked(p, method, m.id)
        assert not d[["call", "rejected", "label"]].isna().any(axis=None)
        assert d.call.dtype == d.rejected.dtype == bool
        assert np.array_equal(d.call, d.label.isin(["Neutrophil", "Neutrophils"]) & ~d.rejected)
        add(method, d.call, d.rejected)
        if method == "ScType":
            add("ScType_broad", d.call | d.label.eq("Granulocytes"), d.rejected)
    if external:
        t = checked(p, "CTM4", m.id)
        s = checked(p, "SingleR", m.id)
    else:
        sr = []
        cr = []
        for sm, sub in m.groupby("sample", sort=False):
            sid = p.name.split("_")[0].lower() + "__" + sm
            r = (
                rd(BENCHMARK_DIR / "R_results" / sid / "SingleR.tsv.gz")
                .set_index("barcode")
                .loc[sub.barcode]
                .rename(
                    columns={
                        "SingleR_label": "label",
                        "SingleR_pruned_provided_cell_set": "source",
                        "SingleR_pruned_frozen_QC": "primary",
                        "SingleR_pruned_alternative_QC": "alt",
                    }
                )
            )
            r.index = sub.index
            sr.append(r)
            cols = [
                "barcode",
                "M4_anchor_identity",
                "CellTypist_Low_label",
                "CellTypist_High_label",
                "CellTypist_Low_identity",
                "CellTypist_High_identity",
            ]
            c = (
                rd(BENCHMARK_DIR / "rna" / (sid + ".tsv.gz"), usecols=cols)
                .set_index("barcode")
                .loc[sub.barcode]
            )
            c.columns = [
                k.replace("M4_anchor_identity", "M4")
                .replace("CellTypist_Low", "CTLow")
                .replace("CellTypist_High", "CTHigh")
                .replace("_identity", "")
                for k in c
            ]
            c.index = sub.index
            cr.append(c)
        t = pd.concat(cr).sort_index()
        s = pd.concat(sr).sort_index()
        assert t.index.equals(m.index) and s.index.equals(m.index)
    add("M4", t.M4, np.zeros(len(m), bool))
    for k in ["CTLow", "CTHigh"]:
        rr = t[k + "_label"].isin(["zero_counts", "unknown"])
        add(k, t[k], rr)
        if k == "CTLow":
            add("CTLow_strict", t[k + "_label"] == "Neutrophils", rr)
    for k, col in [("SingleR_fixed", "source"), ("SingleR_raw", "label")] + [
        ("SR_" + j, j) for j in anchor
    ]:
        add(k, s[col].eq("Neutrophils"), s[col].isin(["unknown", "zero_counts", "QC_fail"]))
    return y, rej


def refs(p, m, external):
    out = {}
    side = None
    stages = None
    if external:
        ref = checked(p, "reference", m.id)
        side = checked(p, "reference_secondary", m.id)
        assert (
            H(p / "reference.tsv.gz")
            == json.loads((p / "gate_lock.json").read_text())["assignments"]
        )
        gates = (
            ["primary", "strict", "iso2", "iso4"]
            if p.name.startswith("Liu")
            else ["primary", "strict", "library", "no_platelet"]
        )
        for k in gates:
            out[k] = ref[k].to_numpy()
        for k in (
            ["dualTB", "dsb35", "dsb3", "dsb5", "heldout"]
            if p.name.startswith("Liu")
            else ["pooled99", "pooled95", "pooled995"]
        ):
            out[k] = side[k].to_numpy()
    elif p.name in ("Plaque", "Kwok"):
        r = []
        for sm, z in m.groupby("sample", sort=False):
            d = (
                rd(
                    BENCHMARK_DIR / "references" / (p.name.lower() + "__" + sm + ".tsv.gz"),
                    usecols=["barcode", "protein_reference"],
                )
                .set_index("barcode")
                .loc[z.barcode]
            )
            d.index = z.index
            r.append(d)
        out["primary"] = pd.concat(r).sort_index().protein_reference.to_numpy()
    elif p.name == "Abc":
        parts = []
        for sm, z in m.groupby("sample", sort=False):
            d = (
                rd(
                    BENCHMARK_DIR / "inputs" / ("abc__" + sm) / "cells.tsv.gz",
                    usecols=["barcode", "physical_truth", "sort_subtype"],
                )
                .set_index("barcode")
                .loc[z.barcode]
            )
            d.index = z.index
            parts.append(d)
        r = pd.concat(parts).sort_index()
        out["primary"] = r.physical_truth.replace({"earlier_neutrophil": "unknown"}).to_numpy()
        stages = r.sort_subtype.fillna("unknown").to_numpy()
    else:
        out["flow"] = np.full(len(m), "unknown", object)
    for k, a in out.items():
        assert set(a) <= set(["positive", "negative", "unknown"]), (p, k, set(a))
    return out, side, stages


def bounds(pos, neg, n, h, k):
    if n == 0 or k == 0:
        return [np.nan, np.nan, "undefined", np.nan]
    u = (n - neg) * k
    l = pos * k
    t = h * n
    return [
        pct(pos, n),
        pct(n - neg, n),
        "above" if t > u else ("below" if t < l else "inside"),
        pct(max(0, t - u, l - t), n * k),
    ]


def rankprob(y, rank):
    n1 = int(y.sum())
    n0 = len(y) - n1
    return (rank[y].sum() - n1 * (n1 + 1) / 2) / (n1 * n0) if n1 * n0 else np.nan


def main(prefix, ctref=False):
    paths = data_dirs([prefix])
    assert paths, prefix
    external = prefix in ["Liu", "KaiserRecon", "KaiserAuthor"]
    flow = rd(STUDY_DIR / "audit/hatje_flow_reference_medians.tsv").set_index(["donor", "tissue"])
    rows = []
    ranks = []
    lineages = []
    ret = []
    checks = []
    for p in paths:
        print(p.name, flush=True)
        m = rd(p / "meta.tsv.gz")
        assert m.id.is_unique
        for name, val in json.loads((p / "ready.json").read_text())["files"].items():
            assert H(p / name) == val
        if ctref:
            ct = checked(p, "CTref", m.id)
            y = {"CTref": ct.call.to_numpy(bool)}
            r = {"CTref": ct.rejected.to_numpy(bool)}
        else:
            y, r = predictions(p, m, external)
        label, side, stage = refs(p, m, external)
        masks = qcmasks(m)
        checks.append(
            dict(
                partition=p.name,
                source=len(m),
                analysis=int(m.analysis.sum()),
                subjects=m.subject.nunique(),
                samples=m["sample"].nunique(),
                gate_source=H(p / "reference.tsv.gz") if external else "archived",
                **{k: H(p / (k + ".tsv.gz")) for k in new},
            )
        )
        for sm, z in m.groupby("sample", sort=False):
            index = z.index[z.analysis].to_numpy()
            assert len(index) > 0 and z.subject.nunique() == 1
            stem = dict(
                dataset=prefix,
                batch=p.name,
                subject=z.subject.iloc[0],
                sample=sm,
                late=bool(z.late.iloc[0]) if "late" in z else False,
            )
            if prefix == "Hatje":
                tissue = z.tissue.iloc[0]
                stem.update(
                    tissue=tissue,
                    technology=p.name[6:],
                    flow_pct=float(flow.loc[(stem["subject"], tissue), "percent"]),
                )
            if prefix == "Kwok":
                stem.update(pair_sample=sm.endswith("_CONV"))
            for gate, group in label.items():
                for drop in (
                    [False, True]
                    if prefix == "Liu" and gate in ["primary", "dsb35", "heldout"]
                    else [False]
                ):
                    ids = index if not drop else index[~m.author_mixed.to_numpy()[index]]
                    n = len(ids)
                    gg = group[ids]
                    pos = gg == "positive"
                    neg = gg == "negative"
                    npos = count(pos)
                    nneg = count(neg)
                    name = gate + ("_no_mixed" if drop else "")
                    for dom, keep0 in masks.items():
                        if dom not in anchor and (
                            drop or gate not in ["primary", "flow", "pooled99", "heldout", "dualTB"]
                        ):
                            continue
                        if dom.startswith("mt") and prefix == "Abc":
                            continue
                        keep = keep0[ids]
                        k = count(keep)
                        pk = count(keep & pos)
                        nk = count(keep & neg)
                        basic = dict(
                            **stem,
                            gate=name,
                            domain=dom,
                            n=n,
                            k=k,
                            P=npos,
                            N=nneg,
                            U=n - npos - nneg,
                            Pk=pk,
                            Nk=nk,
                            Uk=k - pk - nk,
                        )
                        ret.append(basic)
                        clr = None
                        if prefix.startswith("Kaiser") and gate == "primary" and dom in anchor:
                            clr = {
                                v: rankdata(side[v].to_numpy()[ids][keep])
                                for v in ["clr_combo", "clr15", "clr16", "clr3", "clr10"]
                            }
                        for method in (
                            ["CTref"] if ctref else algos + ["ScType_broad", "CTLow_strict"]
                        ):
                            if method == "SingleR" and dom not in anchor:
                                continue
                            if method in ["ScType_broad", "CTLow_strict"] and dom not in anchor:
                                continue
                            key = "SR_" + dom if method == "SingleR" else method
                            pred = y[key][ids] & keep
                            reject = r[key][ids] & keep
                            h = count(pred)
                            tp = count(pos & pred)
                            fp = count(neg & pred)
                            lo, hi, s0, g0 = bounds(npos, nneg, n, h, k)
                            l1, h1, s1, g1 = bounds(pk, nk, k, h, k)
                            rate = pct(h, k)
                            row = dict(
                                **basic,
                                method=method,
                                h=h,
                                reject=count(reject),
                                reject_pos=count(reject & pos),
                                reject_neg=count(reject & neg),
                                tp=tp,
                                fp=fp,
                                rate=rate,
                                ret_pct=pct(k, n),
                                pos_ret=pct(pk, npos),
                                neg_ret=pct(nk, nneg),
                                recovery=pct(tp, npos),
                                conditional=pct(tp, pk),
                                fpr=pct(fp, nk),
                                src_low=lo,
                                src_high=hi,
                                src_side=s0,
                                src_gap=g0,
                                kept_low=l1,
                                kept_high=h1,
                                kept_side=s1,
                                kept_gap=g1,
                            )
                            if prefix == "Hatje":
                                row["mae"] = abs(rate - stem["flow_pct"])
                            rows.append(row)
                            if clr is not None:
                                ranks.append(
                                    dict(
                                        **stem,
                                        method=method,
                                        domain=dom,
                                        n_retained=k,
                                        called=h,
                                        other=k - h,
                                        both20=min(h, k - h) >= 20,
                                        **{a: rankprob(pred[keep], v) for a, v in clr.items()},
                                    )
                                )
                            if stage is not None:
                                for groupname in np.unique(stage[ids]):
                                    ix = stage[ids] == groupname
                                    lineages.append(
                                        dict(
                                            **stem,
                                            domain=dom,
                                            method=method,
                                            subtype=groupname,
                                            n=count(ix),
                                            k=count(ix & keep),
                                            calls=count(ix & pred),
                                            rejected=count(ix & reject),
                                        )
                                    )
    print("Nrows", len(rows), flush=True)
    if ctref:
        prefix = prefix + "_CTref"
    for fn, data in [
        ("metrics", rows),
        ("retention", ret),
        ("links", checks),
        ("antigen", ranks),
        ("subtypes", lineages),
    ]:
        if len(data):
            write(
                pd.DataFrame(data),
                O / (prefix + "_" + fn + (".tsv.gz" if fn == "metrics" else ".tsv")),
            )


if __name__ == "__main__":
    for prefix in sys.argv[1:]:
        if prefix != "--ctref":
            main(prefix, "--ctref" in sys.argv)
