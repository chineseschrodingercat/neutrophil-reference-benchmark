"""Demonstrate actual-data checks. Identical patterns grouped by sample to avoid redistributing cell keys."""

import sys

import numpy as np
import pandas as pd
from paths import BENCHMARK_DIR, QUALITY_DIR, STUDY_DIR, C, D, O, W, rd, write

sys.path.insert(0, str(W.parents[1] / "tool"))
from composition_audit import paired, records, summarize


def smallfile(ds, a):
    def map_call(x):
        assert not x.isna().any()
        return np.where(
            x == "Neutrophils",
            "target",
            np.where(x.isin(["unknown", "zero_counts", "QC_fail"]), "reject", "other"),
        )

    frame = a[["sample", "primary", "alt"]].copy()
    if ds == "kwok":
        frame["reference"] = a.reference
    for key, label in [
        ("call", "provided_cell_set"),
        ("main_after", "frozen_QC"),
        ("alt_after", "alternative_QC"),
    ]:
        frame[key] = map_call(a["SingleR_pruned_" + label])
    for m, v in [("primary", "main_after"), ("alt", "alt_after")]:
        frame.loc[~frame[m], v] = ""
    counts = (
        frame.groupby(list(frame.columns), sort=True, dropna=False)
        .size()
        .rename("count")
        .reset_index()
    )
    counts.insert(1, "cell", ["g" + str(i + 1) for i in range(len(counts))])
    assert counts["count"].sum() == len(a)
    f = W / "tool/examples" / (ds + ".tsv")
    write(counts, f)
    u = summarize(records(f), "primary", "main_after")
    v = summarize(records(f), "alt", "alt_after")
    return u, v


def flows():
    meta = []
    for p in sorted(D.glob("Hatje_*")):
        m = rd(p / "meta.tsv.gz")
        for name, block in m[m.analysis].groupby("sample"):
            sr = rd(BENCHMARK_DIR / "R_results" / ("hatje__" + name) / "SingleR.tsv.gz").set_index(
                "barcode"
            )
            sel = sr.loc[block.barcode].reset_index(drop=True)
            meta.append(
                pd.concat([block[["primary", "alt", "sample"]].reset_index(drop=True), sel], axis=1)
            )
    df = pd.concat(meta, ignore_index=True)
    assert len(df) == 312519
    return smallfile("hatje", df)


def check_window(ds, a, b):
    origin = rd(QUALITY_DIR / "results/anchors.tsv")
    frames = []
    for tag, df in [("primary", a), ("alt", b)]:
        u = pd.DataFrame(df).set_index("sample")
        z = (
            origin[
                (origin["mask"] == tag)
                & (origin.cohort == ds)
                & (origin.method == "SingleR_pruned")
            ]
            .set_index("sample")
            .loc[u.index]
        )
        fixed = (
            origin[
                (origin["mask"] == tag)
                & (origin.cohort == ds)
                & (origin.method == "SingleR_fixed_source")
            ]
            .set_index("sample")
            .loc[u.index]
        )
        for l, r in [
            ("calls", "called"),
            ("reject", "rejected"),
            ("estimate_pct", "pct"),
            ("k", "k"),
            ("n", "n"),
        ]:
            assert np.allclose(u[l], z[r], equal_nan=True, atol=1e-7, rtol=1e-9)
        assert np.array_equal(u.fixed_calls, fixed.called)
        if ds == "kwok":
            for l, r in [("source_side", "src_side"), ("kept_side", "kept_side")]:
                assert np.array_equal(u[l], z[r])
            for l, r in [
                ("fpr_pct", "fpr_pct"),
                ("recovery_pct", "recovery_pct"),
                ("tp", "tp"),
                ("fp", "fp"),
                ("source_gap_pp", "src_gap_pp"),
                ("source_labels_to_relax", "src_labels_to_relax"),
            ]:
                assert np.allclose(u[l], z[r], equal_nan=True)
        else:
            u = u.join(z[["donor", "tech", "tissue", "flow_pct"]])
            u = u[u.tissue == "RBCdepl"].copy()
            u["source_error"] = (u.source_pct - u.flow_pct).abs()
            u["final_error"] = (u.estimate_pct - u.flow_pct).abs()
            u["worsening"] = u.final_error - u.source_error
            u["final_shift_abs"] = u.shift_pp.abs()
            u["fixed_shift_abs"] = u.selection_pp.abs()
            assert (u.worsening.abs() <= u.final_shift_abs + 1e-9).all()
            r = rd(QUALITY_DIR / "results/random_retention.tsv")
            u = u.join(
                r[(r.cohort == ds) & (r["mask"] == tag)]
                .set_index("sample")
                .outside.rename("outside_random")
            )
            assert u.outside_random.notna().all()
        frames.append(u.assign(domain=tag).reset_index())
    return pd.concat(frames, ignore_index=True)


def run():
    pairs = rd(STUDY_DIR / "audit/kwok_acute_recovery_pairs.tsv")
    pf = pairs[["patient_id", "acute_id", "recovery_id"]].copy()
    pf.columns = ["pair", "acute", "recovery"]
    write(pf, W / "tool/examples/pairs.tsv")
    a, b = smallfile("kwok", rd(C / "Kwok/labels.tsv.gz"))
    kw = check_window("kwok", a, b)
    write(kw, O / "tool_Kwok.tsv")
    paired_results = pd.DataFrame(paired(a, b, pf.to_dict("records")))
    direct = (
        rd(QUALITY_DIR / "results/patient_decomposition.tsv")
        .query('mask=="alt"')
        .set_index("patient")
        .loc[paired_results.pair]
    )
    assert np.allclose(direct.native_pct_change_vs_primary, paired_results.shift_pp)
    for col in ["negative", "positive", "unknown"]:
        paired_results[col + "_shift_pp"] = (
            paired_results["second_" + col + "_selection_pp"]
            - paired_results["first_" + col + "_selection_pp"]
        )
        assert np.allclose(paired_results[col + "_shift_pp"], direct[col + "_pp_change_vs_primary"])
    assert (paired_results.source_change_lower_pp < 0).all() and (
        paired_results.source_change_upper_pp > 0
    ).all()
    write(paired_results, O / "tool_pairs.tsv")
    h = check_window("hatje", *flows())
    assert len(h) == 24 and h.donor.nunique() == 6
    write(h, O / "tool_Hatje.tsv")
    indicators = []
    for domain, s in h.groupby("domain"):
        for excl in [False, True]:
            d = s[s.donor != "Donor2"] if excl else s
            for what in ["final_shift_abs", "fixed_shift_abs", "outside_random"]:
                for X, Y in [(1, 1), (5, 5), (10, 10), (5, 0), (5, 1), (5, 10)]:
                    if what == "outside_random" and X != 5:
                        continue
                    v = d[what] > X if what != "outside_random" else d.outside_random.astype(bool)
                    actual = d.worsening > Y
                    TP = int((v & actual).sum())
                    FP = int((v & ~actual).sum())
                    TN = int((~v & ~actual).sum())
                    FN = int((~v & actual).sum())
                    if what == "final_shift_abs" and X <= Y:
                        assert FN == 0
                    indicators.append(
                        dict(
                            domain=domain,
                            exclude_donor2=excl,
                            diagnostic=what,
                            n_preparations=len(d),
                            donors=d.donor.nunique(),
                            warning_gt_pp=X if what != "outside_random" else None,
                            worsening_gt_pp=Y,
                            tp=TP,
                            fp=FP,
                            tn=TN,
                            fn=FN,
                            warnings=TP + FP,
                            worse=TP + FN,
                            false_alarms_pct_of_non_events=100 * FP / (TN + FP)
                            if TN + FP
                            else None,
                            missed_pct_of_events=100 * FN / (FN + TP) if FN + TP else None,
                        )
                    )
    evals = pd.DataFrame(indicators)
    write(evals, O / "Hatje_warning_audit.tsv")
    print(
        evals.query(
            "diagnostic=='final_shift_abs' and warning_gt_pp==5 and not exclude_donor2"
        ).to_string(index=False)
    )
    print("PASS", len(kw), len(paired_results), len(h))


if __name__ == "__main__":
    run()
