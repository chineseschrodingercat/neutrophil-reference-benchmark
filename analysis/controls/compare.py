"""Join controls after scoring. Preserves source denominators and all rejection states."""

import numpy as np
import pandas as pd
from paths import C, O, rd, targets, write


def scores(tag):
    f = C / tag
    a = rd(f / "labels.tsv.gz")
    m = a[a.primary].reset_index(drop=True)
    assert m.id.equals(rd(f / "query.tsv").id)
    K = m.reference.eq("positive")
    N = m.reference.eq("negative")
    keep = K | N
    methods = []
    per = []
    wide = m[["id", "sample", "subject", "reference", "umi", "n_genes"]].copy()

    def record(method, depth, y, r):
        assert y.index.equals(m.index) and len(y) == len(m) and not (y & r).any()
        wide[method + "_" + str(depth)] = y.astype("int8") - r.astype("int8")
        v = m[["sample", "subject"]].copy()
        v = v.assign(
            panel=tag,
            method=method,
            depth=depth,
            called=y,
            rejected=r,
            positive=K,
            negative=N,
            tp=K & y,
            fp=N & y,
            rejected_pos=K & r,
            rejected_neg=N & r,
            k=1,
        )
        v = v.groupby(["panel", "method", "depth", "sample", "subject"], as_index=False).sum()
        sp = a.reference.eq("positive").groupby(a["sample"]).sum()
        v["source_P"] = v["sample"].map(sp)
        per.append(v)
        methods.append(
            dict(
                panel=tag,
                method=method,
                depth=depth,
                source_P=int(sp.sum()),
                kept_P=K.sum(),
                kept_N=N.sum(),
                tp=int((K & y).sum()),
                fp=int((N & y).sum()),
                end_to_end_pct=100 * (K & y).sum() / sp.sum(),
                conditional_pct=100 * y[K].mean(),
                fp_pct=100 * y[N].mean(),
                reject_pos=(K & r).sum(),
                reject_neg=(N & r).sum(),
                total_called=y.sum(),
                rejected=r.sum(),
            )
        )

    for depth in [100] if tag == "Plaque" else [100, 50, 25]:
        for name in (
            ["Blueprint", "SinhaMatched", "BlueprintMatched"] if depth == 100 else ["Blueprint"]
        ):
            z = rd(f / f"SR_{name}_{depth}.tsv.gz")
            assert z.id.equals(m.id)
            if name == "Blueprint" and depth == 100:
                assert z.label.equals(m.SingleR_label)
                assert z.pruned.equals(m.SingleR_pruned_frozen_QC)
            for col in ["label", "pruned"]:
                y = z[col].isin(targets)
                record(
                    "SingleR_" + name + "_" + col, depth, y, z[col].isin(["unknown", "zero_counts"])
                )
        for name in (
            [
                "Low",
                "High",
                "Low_restricted",
                "High_restricted",
                "Sinha",
                "Sinha_restricted",
                "Sinha1593",
                "SinhaFine",
            ]
            if depth == 100
            else ["Low", "High", "Sinha"]
        ):
            z = rd(f / f"CT_{name}_{depth}.tsv.gz")
            assert z.id.equals(m.id)
            record("CT_" + name, depth, z.call, z.rejected)
            if name in ("Low", "High") and depth == 100:
                assert (z.call == m[f"CellTypist_{name}_identity"]).all()
                record(
                    "CT_" + name + "_wide",
                    depth,
                    z.label.isin(targets + ["Promyelocytes", "Myelocytes"]),
                    z.rejected,
                )
                # Immune_All_High has no Neutrophils class. A strict-only score is inapplicable.
                if name == "Low":
                    record("CT_Low_strict", depth, z.label.eq("Neutrophils"), z.rejected)
    record("M4", 100, m.M4_anchor_identity, pd.Series(False, index=m.index))
    write(wide, C / tag / "trace_calls.tsv.gz")
    reasons = pd.DataFrame(
        dict(
            fewer_than_four=m.neut_hits < 4,
            no_anchor=m[["hit_" + g for g in ["FCGR3B", "CSF3R", "CXCR2", "CEACAM8", "LTF"]]].sum(
                axis=1
            )
            == 0,
            monocyte=m.monocyte_hits >= 2,
            competing=m[["NK_hits", "T_hits", "B_hits", "epithelial_hits", "erythroid_hits"]].max(
                axis=1
            )
            >= 2,
        )
    )
    assert (reasons.any(axis=1) == ~m.M4_anchor_identity).all()
    g = (
        reasons.assign(reference=m.reference, panel=tag)
        .groupby(["panel", "reference", *reasons.columns])
        .size()
        .rename("n")
        .reset_index()
    )
    return methods, per, g


def run():
    total = []
    samples = []
    m4 = []
    for tag in ["Kwok", "Abc", "Plaque"]:
        s, p, m = scores(tag)
        total.extend(s)
        samples.extend(p)
        m4.append(m)
        print(tag, "PASS", len(s))
    tab = pd.DataFrame(total)
    write(tab, O / "mechanism_controls.tsv")
    per = pd.concat(samples, ignore_index=True)
    write(per, O / "mechanism_by_sample.tsv.gz")
    pp = per[per.panel == "Kwok"].copy()
    pp["rec"] = 100 * pp.tp / pp.source_P.replace(0, np.nan)
    pp["fpr"] = 100 * pp.fp / pp.negative.replace(0, np.nan)
    mean = pp.groupby(["method", "depth", "subject"], as_index=False)[["rec", "fpr"]].mean()
    write(mean, O / "Kwok_mechanism_by_participant.tsv")
    write(pd.concat(m4), O / "M4_intersections.tsv")
    z = rd(C / "Abc/collapsed.tsv")
    a = rd(C / "Abc/labels.tsv.gz")
    assert a.id.equals(z.id)
    z["sort_subtype"] = a.sort_subtype
    z["alias"] = a.donor_alias
    z["changed"] = z.pruned != z.collapsed
    z["new_target"] = z.collapsed.isin(targets)
    summary = z.groupby(["alias", "sort_subtype"], dropna=False, as_index=False).agg(
        n=("id", "size"),
        genes_changed=("genes_changed", "sum"),
        retained=("collapsed_primary", "sum"),
        changed_accepted_label=("changed", "sum"),
        target_after=("new_target", "sum"),
    )
    write(summary, O / "ABC_collapse_check.tsv")
    print(
        tab.query("panel=='Kwok'")[
            ["method", "depth", "tp", "fp", "reject_pos", "reject_neg"]
        ].to_string(index=False)
    )


if __name__ == "__main__":
    run()
