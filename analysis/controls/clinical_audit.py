"""Verify core counts, specificity/recovery denominators, sample structure and sign family."""

import sys
from fractions import Fraction
from math import comb

import h5py
import numpy as np
import pandas as pd
from paths import (
    ANNOTATION_DIR,
    QUALITY_DIR,
    STUDY_DIR,
    C,
    D,
    O,
    R,
    T,
    W,
    genes,
    rd,
    write,
)
from scipy.stats import binomtest

sys.path.insert(0, str(W.parents[1] / "tool"))
from composition_audit import bounds


def inventory():
    gs = {
        p.name: set(k for k in genes(p) if k.startswith("MT-"))
        for p in D.glob("*")
        if (p / "genes.txt").exists() and p.name != "Training"
    }
    shared = set.intersection(*[g for g in gs.values() if g])
    assert len(shared) == 12 and "MT-ATP8" not in shared
    rows = []
    for name, g in gs.items():
        ident = name.startswith("Kaiser")
        if ident:
            with h5py.File(
                R / "external/Kaiser_10402868" / ("sepsis" + name[-1] + "_raw_feature_bc_matrix.h5")
            ) as h:
                v = h["matrix/features"]
                n = v["name"].asstr()[:]
                k = v["feature_type"].asstr()[:]
                x = [s for s in n[k == "Gene Expression"] if s.startswith("MT-")]
                assert len(g) == len(x) == 13 and g == set(x)
        rr = g & {"MT-RNR1", "MT-RNR2"}
        rows.append(
            dict(
                dataset=name,
                original=len(g),
                coding=len(g - rr),
                ribosomal=len(rr),
                common=len(shared & g),
                extra=",".join(sorted(g - shared)),
                measured=bool(g),
                verified_kaiser_h5=ident,
                symbols=",".join(sorted(g)),
            )
        )
    write(pd.DataFrame(rows), O / "MT_inventory.tsv")
    g = rd(ANNOTATION_DIR / "results/external_qc_retention.tsv")
    assert (
        g.query("dataset=='KaiserRecon' and gate=='pooled99' and mask=='alt_common'").k.item()
        - g.query("dataset=='KaiserRecon' and gate=='pooled99' and mask=='alt'").k.item()
    ) == 18


def audit():
    ids = rd(STUDY_DIR / "audit/kwok_acute_recovery_pairs.tsv")
    assert (ids.sex_match & ids.age_match).all() and ids.patient_id.nunique() == len(ids) == 9
    assert set(ids.loc[ids.acute_batch == ids.recovery_batch, "patient_id"]) == {
        "S066",
        "S099",
        "S104",
    }
    x = rd(C / "Kwok/labels.tsv.gz")
    assert len(x) == 272993 and x.subject.nunique() == 39
    y = rd(C / "kwok_protein_only.tsv.gz")
    assert set(y.columns) == set(
        "barcode sample original joint15_16 posterior90 posterior99 no_fallback".split()
    )
    x = x.merge(y, on=["sample", "barcode"], validate="one_to_one")
    assert x.reference.equals(x.original.map({1: "positive", -1: "negative", 0: "unknown"}))
    assert len(x) == 272993
    for id in ids.itertuples():
        for p, n in [(id.acute_id, id.acute_cells), (id.recovery_id, id.recovery_cells)]:
            s = x[x["sample"] == p]
            assert len(s) == n and s.subject.unique().tolist() == [id.patient_id]
    # Rounding is confined to display. Integer cross-products determine boundaries.
    vals = []
    sums = []
    cuts = []
    for name in ("original", "joint15_16", "posterior90", "posterior99", "no_fallback"):
        for sm, s in x.groupby("sample", sort=False):
            phase = (
                "recovery"
                if sm in set(ids.recovery_id)
                else ("acute" if sm in set(ids.acute_id) else "other")
            )
            p = s[name].eq(1)
            neg = s[name].eq(-1)
            for dom, key in [("primary", "frozen_QC"), ("alt", "alternative_QC")]:
                keep = s[dom]
                z = s["SingleR_pruned_" + key]
                c = z.eq("Neutrophils")
                assert not (c & ~keep).any()
                n = len(s)
                k = int(keep.sum())
                h = int(c.sum())
                P = int(p.sum())
                N = int(neg.sum())
                PK = int((p & keep).sum())
                NK = int((neg & keep).sum())
                left = bounds(n, P, N, h, k)
                right = bounds(k, PK, NK, h, k)
                vals.append(
                    dict(
                        gate=name,
                        sample=sm,
                        subject=s.subject.iloc[0],
                        phase=phase,
                        domain=dom,
                        n=n,
                        k=k,
                        P=P,
                        N=N,
                        U=n - P - N,
                        Pk=PK,
                        Nk=NK,
                        h=h,
                        tp=int((p & c).sum()),
                        fp=int((neg & c).sum()),
                        reject=int((keep & z.eq("unknown")).sum()),
                        q=100 * h / k,
                        source_lower=left["lower"],
                        source_upper=left["upper"],
                        source_side=left["side"],
                        source_gap=left["gap_pp"],
                        source_above=left["above_pp"],
                        relax=left["labels_to_relax"],
                        retained_side=right["side"],
                        retained_gap=right["gap_pp"],
                        width=left["width_pp"],
                    )
                )
    a = pd.DataFrame(vals)
    write(a, O / "Kwok_protein_sensitivity_by_sample.tsv")
    for (name, dom), z in a.groupby(["gate", "domain"]):
        for st, u in [
            ("all", z),
            ("paired18", z[z.phase != "other"]),
            ("convalescent", z[z.phase == "recovery"]),
        ]:
            r = u[["n", "k", "P", "N", "U", "Pk", "Nk", "h", "tp", "fp", "reject"]].sum().to_dict()
            hi = u.source_side == "above"
            nrel = u.loc[hi, "relax"] / u.loc[hi, "N"]
            sums.append(
                dict(
                    gate=name,
                    domain=dom,
                    subset=st,
                    samples=len(u),
                    units=u.subject.nunique(),
                    **r,
                    positive_ret_pct=100 * r["Pk"] / r["P"] if r["P"] else None,
                    negative_ret_pct=100 * r["Nk"] / r["N"] if r["N"] else None,
                    unknown_pct=100 * r["U"] / r["n"],
                    above=hi.sum(),
                    below=(u.source_side == "below").sum(),
                    inside_retained=(u.retained_side == "inside").sum(),
                    without_neg=(u.N == 0).sum(),
                    without_pos=(u.P == 0).sum(),
                    median_signed_excess=u.source_above.median(),
                    median_gap_above=u.loc[hi, "source_gap"].median() if hi.any() else None,
                    above_allowing_20=(hi & (u.relax > u.N // 5)).sum(),
                    min_fraction_relax=nrel.min() if len(nrel) else None,
                )
            )
        z = z.set_index("sample")
        for row in ids.itertuples():
            acute = z.loc[row.acute_id]
            rec = z.loc[row.recovery_id]
            cuts.append(
                dict(
                    gate=name,
                    domain=dom,
                    pair=row.patient_id,
                    same_batch=row.acute_batch == row.recovery_batch,
                    acute_q=acute.q,
                    rec_q=rec.q,
                    delta=rec.q - acute.q,
                    lower=rec.source_lower - acute.source_upper,
                    upper=rec.source_upper - acute.source_lower,
                    rec_gap=rec.source_gap,
                    rec_side=rec.source_side,
                )
            )
    s = pd.DataFrame(sums)
    w = pd.DataFrame(cuts)
    write(s, O / "Kwok_protein_sensitivity.tsv")
    write(w, O / "Kwok_range_pairs.tsv")
    print(
        s.loc[
            (s.domain == "alt"),
            [
                "gate",
                "subset",
                "P",
                "N",
                "U",
                "Pk",
                "Nk",
                "unknown_pct",
                "above",
                "below",
                "median_gap_above",
                "above_allowing_20",
            ],
        ]
        .round(3)
        .to_string(index=False)
    )
    assert ((w.query('gate=="original"').lower < 0) & (w.query('gate=="original"').upper > 0)).all()
    assert s.query('gate=="original" and domain=="alt" and subset=="all"').above.item() == 24
    for val in ["frozen_QC", "alternative_QC"]:
        orig = rd(T / "kwok_all_patient_pairs.tsv")
        orig = orig[(orig.domain == val) & (orig.method == "SingleR_pruned")].set_index("patient")
        r = (
            w[(w.gate == "original") & (w.domain == ("primary" if val == "frozen_QC" else "alt"))]
            .set_index("pair")
            .loc[orig.index]
        )
        assert np.allclose(orig.method_change_pp, r.delta)
        # Original paired protein bounds on a retained domain and new source-level bounds serve distinct purposes.

    def calc(a):
        lo = sum(a < -1e-12)
        up = sum(a > 1e-12)
        n = lo + up
        v = Fraction(2 * sum(comb(n, i) for i in range(min(lo, up) + 1)), 2**n)
        assert (
            abs(binomtest(up, n, p=0.5, alternative="two-sided").pvalue - float(min(v, 1))) < 1e-12
        )
        return [n, up, lo, float(min(v, 1))]

    tests = rd(T.parent / "statistical_annotations.tsv")
    av = rd(QUALITY_DIR / "results/anchors.tsv")
    av = av[(av.cohort == "kwok") & (av["mask"] == "primary")]
    rr = w[w.gate == "original"].pivot(index="pair", columns="domain", values="delta")
    tab = []
    orig_diff = rd(T.parent / "statistical_annotation_unit_differences.tsv")
    for row in tests.itertuples():
        if row.panel == "Figure4_C":
            diff = rr.alt - rr.primary
        else:
            col = "recovery_pct" if row.panel == "Figure2_C" else "fpr_pct"
            b = av.groupby(["donor", "method"])[col].mean().unstack()
            diff = (b[row.comparison_A] - b[row.comparison_B]).dropna()
        # Filter summaries are rounded. Recheck unrounded signs against the deposited unit array.
        orig = (
            orig_diff[orig_diff.test_id == row.test_id]
            .dropna(subset=["difference_pp"])
            .set_index("unit")
            .difference_pp
        )
        assert set(diff.index) == set(orig.index) and np.allclose(
            orig.loc[diff.index], diff, atol=1e-8
        ), row.test_id
        n, pos, neg, pval = calc(orig)
        assert (n, pos, neg) == (row.n_non_tied, row.n_positive, row.n_negative)
        assert np.isclose(pval, row.p_raw, atol=1e-18)
        tab.append(
            dict(
                id=row.test_id,
                n=len(orig),
                n_nonzero=n,
                higher=pos,
                lower=neg,
                ties=len(orig) - n,
                p_raw=pval,
            )
        )
    k = pd.DataFrame(tab)
    mm = k.p_raw.sort_values()
    k["p_holm"] = (mm * np.arange(len(mm), 0, -1)).cummax().clip(upper=1)
    assert np.allclose(k.p_holm, tests.p_Holm, atol=1e-18)
    write(k, O / "sign_Holm_recalculated.tsv")
    print("tests verified", k.p_holm.tolist())


if __name__ == "__main__":
    inventory()
    audit()
