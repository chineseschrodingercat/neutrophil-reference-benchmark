"""Offline reproduction at the level of saved model predictions and measured reference classes."""

import hashlib
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

from replay_metrics import (
    BASE,
    DEST,
    DIR,
    M,
    baselines,
    check,
    export,
    grid,
    signature_table,
    tsv,
)


def cmd(*args):
    print("Running", *map(str, args[:1]), flush=True)
    subprocess.run([sys.executable, "-B", *map(str, args)], cwd=BASE, check=True)


def integrity():
    manifest = json.loads((BASE / "MANIFEST.json").read_text("utf8"))
    for f, digest in manifest["sha256"].items():
        path = BASE / f
        if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError("Input hash mismatch: " + f)
    print("Verified files", len(manifest["sha256"]))


def metric_test(frame):
    z = frame.query('dataset=="Kwok" and gate=="primary"')
    print("Pooled counts in Kwok under primary QC")
    q = (
        z[z.domain == "primary"]
        .groupby("method")[["P", "Pk", "N", "Nk", "tp", "fp", "reject"]]
        .sum()
    )
    assert q.tp.to_dict() == dict(
        SingleR=146808,
        SingleR_fixed=146825,
        SingleR_raw=147582,
        M4=122100,
        CTLow=113,
        CTHigh=49,
        CTref=147539,
        Seurat=147582,
        scANVI=146993,
        ScType=61417,
        SCN=147397,
    )
    print(q.to_string())
    paired = tsv(BASE / "tool/examples/pairs.tsv")
    assert len(paired) == 9 and not paired.duplicated("pair").any()
    out = []
    for mode in M:
        for dom in ["source", "primary", "alt"]:
            s = z[(z.method == mode) & (z.domain == dom)].set_index("sample")
            r = s.loc[paired.recovery].reset_index()
            a = s.loc[paired.acute].reset_index()
            vals = r.rate - a.rate
            lo = 100 * (r.P / r.n + a.N / a.n - 1)
            hi = 100 * (1 - r.N / r.n - a.P / a.n)
            assert ((lo <= 0) & (hi >= 0)).all()
            out.extend(
                dict(
                    method=mode,
                    domain=dom,
                    pair=pair,
                    change_pp=vals[i],
                    lower_pp=lo[i],
                    upper_pp=hi[i],
                    source_side_recovery=r.src_side[i],
                )
                for i, pair in enumerate(paired.pair)
            )
    c = pd.DataFrame(out)
    y = tsv(DIR / "annotation/Kwok_patient_pairs.tsv")
    m = c.merge(y, on=["method", "domain", "pair"], validate="one_to_one")
    assert len(m) == len(c) == 297
    check(m.change_pp, m.change, "nine pair changes")
    check(m.source_side_recovery, m.src_side_r, "paired source intervals")
    export(c, "paired_results")
    g = z.query('domain=="alt" and method=="SingleR"')
    assert g.Pk.sum() == 116319 and g.Nk.sum() == 652
    assert (g.src_side == "above").sum() == 24 and (g.kept_side == "inside").sum() == 48
    zz = g[g["sample"].isin(list(paired.acute) + list(paired.recovery))]
    assert list(zz[["n", "P", "N", "U", "Pk", "Nk"]].sum()) == [
        104797,
        57606,
        10257,
        36934,
        45600,
        277,
    ]
    vals = c[c.method == "SingleR"].pivot(index="pair", columns="domain", values="change_pp")
    assert ((vals.alt - vals.primary) > 0).all()
    assert [(vals[k] < 0).sum() for k in ("primary", "alt")] == [9, 3]
    assert round((vals.alt - vals.primary).mean(), 4) == 17.3235
    for mode, down, delta in [("Seurat", 7, -0.99), ("scANVI", 6, -0.92), ("SCN", 7, -1)]:
        v = c[(c.domain == "alt") & (c.method == mode)]
        assert (
            (v.change_pp < 0).sum() == down
            and round(v.change_pp.mean(), 2) == delta
            and (v.source_side_recovery == "above").sum() == 9
        )
    for ds, gt, neg, kept in [
        ("KaiserRecon", "pooled99", 1424, 1401),
        ("Liu", "dualTB", 50705, 47091),
        ("Plaque", "primary", 6363, 5674),
    ]:
        d = frame[
            (frame.dataset == ds)
            & (frame.gate == gt)
            & (frame.method == "SingleR")
            & (frame.domain == "alt")
        ]
        assert d.N.sum() == neg and d.Nk.sum() == kept, (ds, d.N.sum(), d.Nk.sum())
    print("Paired changes, source versus retained bounds and distinct denominators verified")


def diagnostics():
    cmd("tool/test_audit.py")
    with tempfile.TemporaryDirectory() as td:
        for role, fn in [("rna", "hatje"), ("reference", "kwok")]:
            target = Path(td) / role
            extra = ["--rna-only"] if role == "rna" else ["--pairs", "tool/examples/pairs.tsv"]
            cmd(
                "tool/composition_audit.py",
                "tool/examples/" + fn + ".tsv",
                "--keep",
                "primary",
                "--after",
                "main_after",
                "--compare-keep",
                "alt",
                "--compare-after",
                "alt_after",
                "--out",
                target,
                *extra,
            )
            actual = pd.concat(
                [
                    pd.read_csv(target / (name + ".csv")).assign(domain=label)
                    for name, label in [("first", "primary"), ("second", "alt")]
                ]
            )
            expected = tsv(
                BASE / "data/controls" / ("tool_" + ("Hatje" if role == "rna" else "Kwok") + ".tsv")
            )
            if role == "rna":
                assert len(actual) == 42 and "tp" not in actual
                actual = actual[actual["sample"].isin(expected["sample"])]
            keys = ["sample", "domain"]
            obs = actual.set_index(keys).sort_index()
            ref = expected.set_index(keys).sort_index()
            assert obs.index.equals(ref.index)
            for k in obs:
                check(obs[k], ref[k], (fn, k))
            if role == "reference":
                a = pd.read_csv(target / "paired.csv").set_index("pair").sort_index()
                e = tsv(BASE / "data/controls/tool_pairs.tsv").set_index("pair").sort_index()
                for k in a:
                    check(a[k], e[k], k)
            else:
                warning = tsv(BASE / "data/controls/Hatje_warning_audit.tsv")
                for t in warning.itertuples():
                    s = expected[expected.domain == t.domain]
                    if t.exclude_donor2:
                        s = s[s.donor != "Donor2"]
                    loss = np.abs(s.estimate_pct - s.flow_pct) - np.abs(s.source_pct - s.flow_pct)
                    shift = np.abs(
                        s["estimate_pct" if t.diagnostic == "final_shift_abs" else "fixed_pct"]
                        - s.source_pct
                    )
                    hit = shift > t.warning_gt_pp
                    event = loss > t.worsening_gt_pp
                    if t.diagnostic == "outside_random":
                        from scipy.stats import hypergeom

                        lo, hi = hypergeom.interval(
                            0.95, s.n.to_numpy(), s.source_calls.to_numpy(), s.k.to_numpy()
                        )
                        hit = (s.fixed_calls < lo) | (s.fixed_calls > hi)
                        check(hit, s.outside_random, "hypergeometric reference check")
                    assert [
                        sum(hit & event),
                        sum(hit & ~event),
                        sum(~hit & ~event),
                        sum(~hit & event),
                    ] == [t.tp, t.fp, t.tn, t.fn]
                print("Checked flow comparisons", len(warning))
    print("Both CLI examples passed")


def other_controls(z):
    v = tsv(DIR / "controls/Kwok_logit_components.tsv")
    check(v.nonzero_mean + v.absent_baseline + v.intercept, v.mean_margin, "score terms")
    a = tsv(DIR / "controls/CellTypist_destinations.tsv")
    for method, name, n in [("Low", "Classical monocytes", 133153), ("High", "Monocytes", 147062)]:
        q = a[
            (a.dataset == "Kwok")
            & (a.reference == "positive")
            & (a.depth == 100)
            & (a.model == method)
        ]
        assert q.cells.sum() == 147620 and q.loc[q.destination == name, "cells"].sum() == n
    abc = z[(z.cohort == "Abc") & z["sort"].isin(["kineNK", "toxiNK"])]
    assert abc["count"].sum() == 230 and abc.loc[abc.SR_primary == 1, "count"].sum() == 64
    bm = abc[(abc["sort"] == "kineNK") & abc["sample"].str.contains("BM")]
    assert bm["count"].sum() == 58 and bm.loc[bm.SR_primary == 1, "count"].sum() == 55
    assert (
        bm.loc[
            (bm[["SR_primary", "Seurat", "scANVI", "ScType", "SCN"]] == 1).all(axis=1), "count"
        ].sum()
        == 42
    )
    audit = tsv(DIR / "controls/MT_inventory.tsv")
    k = audit[audit.dataset.str.startswith("Kaiser")]
    assert len(k) == 2 and (k.coding == 13).all() and (k.common == 12).all()
    print("Score decomposition, destinations, sorted-cell errors and MT inventory checked")


def retention_checks():
    """Compare source RNA labels and physical sorts with the sample-level QC counts."""
    inputs = BASE / "figure_inputs/sources"
    qc = tsv(inputs / "QC_by_sample.tsv")
    labels = tsv(inputs / "hatje_source_label_QC_decomposition.tsv")
    labels = labels[labels.domain == "alternative_QC"].set_index("sample").sort_index()
    v = tsv(BASE / "data/controls/Hatje_retention.tsv").set_index("sample").sort_index()
    h = qc[qc.dataset == "hatje"].set_index("sample").sort_index()
    assert len(v) == 21 and v.index.is_unique
    assert v.index.equals(labels.index) and v.index.equals(h.index)
    for key in [
        "donor", "technology", "tissue", "source_neutrophils", "source_other",
        "source_neutrophils_retained", "source_other_retained",
    ]:
        check(v[key], labels[key], key)
    check(v.cells, h.provided, "Hatje input")
    check(v.cells_retained, h.alternative_QC, "Hatje retained")
    check(v.mt_ge10, h.relaxed_fail_mito_ge10, "mitochondrial exclusion")
    check(v.cells, v.source_neutrophils + v.source_other, "Hatje labels")
    check(v.cells_retained, v.source_neutrophils_retained + v.source_other_retained, "retained labels")
    for key, numerator, denominator in [
        ("retained_pct", "cells_retained", "cells"),
        ("mt_ge10_pct", "mt_ge10", "cells"),
        ("neutrophil_retention_pct", "source_neutrophils_retained", "source_neutrophils"),
        ("other_retention_pct", "source_other_retained", "source_other"),
    ]:
        check(100 * v[numerator] / v[denominator], v[key], key)
    pooled = v.groupby("technology")[["source_other", "source_other_retained"]].sum()
    pct = (100 * pooled.source_other_retained / pooled.source_other).round(2)
    assert pct.to_dict() == {"10X3prime": 14.95, "10Xfixed": 87.24, "HIVE": 89.17, "Parse": 88.94}

    # The same sort is reported once per method. Count each partition only once.
    raw = tsv(inputs / "abc_by_donor_subtype.tsv")
    raw = raw[raw.domain == "alternative_QC"]
    keys = ["sample", "subtype", "physical_truth"]
    assert raw.groupby(keys)[["provided", "qc"]].nunique().eq(1).all().all()
    sorts = raw.drop_duplicates(keys)
    a = qc[qc.dataset == "abc"].set_index("sample").sort_index()
    totals = sorts.groupby("sample")[["provided", "qc"]].sum()
    assert totals.index.equals(a.index)
    check(totals.provided, a.provided, "ABC input")
    check(totals.qc, a.alternative_QC, "ABC retained")
    assert (a.relaxed_fail_genes_lt100 == 0).all()
    check(a.provided - a.alternative_QC, a.relaxed_fail_genes_gt2500, "ABC upper gene limit")
    labelled = sorts[sorts.physical_truth.isin(["positive", "negative"])]
    negative = labelled[labelled.physical_truth == "negative"]
    mono = negative[negative.subtype.isin(["claM", "interM", "nonM"])]
    mature = labelled[labelled.physical_truth == "positive"]
    for subset, expected in [(negative, (2008, 1380)), (mono, (471, 59)), (mature, (103, 95))]:
        assert tuple(subset[["provided", "qc"]].sum()) == expected
    by_sort = labelled.groupby(["sample", "physical_truth"])[["provided", "qc"]].sum()
    assert len(by_sort) == 14
    export(by_sort.reset_index(), "abc_retention")
    print("Checked 21 Hatje preparations and 14 ABC sorting partitions")
    return v, by_sort


def verify_retention_strata(hatje, abc):
    """Include platelets in Hatje source counts but not in the flow comparison."""
    strata = tsv(DIR / "strata.tsv.gz")
    unpruned_retention(hatje, strata)
    h = strata[strata.cohort == "Hatje"]
    kept = h[(h.gene_floor >= 100) & (h.gene_ceiling <= 2500) & (h.mt_lt10 == 1)]
    for key, frame in [("cells", h), ("cells_retained", kept), ("mt_ge10", h[h.mt_lt10 == 0])]:
        counts = frame.groupby("sample")["count"].sum()
        check(counts.reindex(hatje.index, fill_value=0), hatje[key], key)
    a = strata[(strata.cohort == "Abc") & strata.reference.isin(["positive", "negative"])]
    assert (a.mt_lt10 == -1).all() and (a.gene_floor >= 100).all()
    for key, frame in [("provided", a), ("qc", a[a.gene_ceiling <= 2500])]:
        counts = frame.groupby(["sample", "reference"])["count"].sum()
        assert counts.index.equals(abc.index)
        check(counts, abc[key], key)


def unpruned_retention(hatje, strata=None):
    """Hold the source SingleR calls fixed. The input here includes Hatje platelets."""
    expected = tsv(BASE / "data/controls/SingleR_retention.tsv")
    keys = ["study", "group"]
    ref = expected.set_index(keys).sort_index()
    assert len(ref) == 5 and ref.index.is_unique
    qc = tsv(BASE / "figure_inputs/sources/QC_by_sample.tsv")
    q = qc[qc.dataset.isin(["kwok", "hatje"])].copy()
    q["study"] = q.dataset.str.capitalize()
    q["group"] = q["sample"].map(hatje.technology)
    q.loc[q.study == "Kwok", "group"] = "whole_blood"
    assert q.group.notna().all() and not q.duplicated(["study", "sample"]).any()
    totals = q.groupby(keys).agg(
        samples=("sample", "size"), cells=("provided", "sum"), retained=("alternative_QC", "sum")
    )
    assert totals.index.equals(ref.index)
    for k in totals:
        check(totals[k], ref[k], k)
    assert (ref.retained_other <= ref.source_other).all()
    assert (ref.retained_other <= ref.retained).all()
    check(100 * ref.retained_other / ref.source_other, ref.retained_other_pct, "retention")

    if strata is not None:
        a = strata[strata.cohort.isin(["Kwok", "Hatje"])].copy()
        assert a.SingleR_raw.isin([0, 1]).all()
        a["study"] = a.cohort
        a = a.merge(q[["study", "sample", "group"]], on=["study", "sample"],
                    how="left", validate="many_to_one")
        assert a.group.notna().all()
        other = a.SingleR_raw == 0
        keep = (a.gene_floor >= 100) & (a.gene_ceiling <= 2500) & (a.mt_lt10 == 1)
        a["retained"] = a["count"].where(keep, 0)
        a["source_other"] = a["count"].where(other, 0)
        a["retained_other"] = a["count"].where(keep & other, 0)
        result = a.groupby(keys).agg(
            samples=("sample", "nunique"), cells=("count", "sum"), retained=("retained", "sum"),
            source_other=("source_other", "sum"), retained_other=("retained_other", "sum")
        )
        result["retained_other_pct"] = 100 * result.retained_other / result.source_other
        assert result.index.equals(ref.index)
        for k in result:
            check(result[k], ref[k], k)
        export(result.reset_index(), "singleR_retention")
        print("Reconstructed retention for unpruned source calls from all Kwok and Hatje cells")
    else:
        export(expected, "singleR_retention")
        print("Checked pooled unpruned retention against sample totals; --full also uses joint counts")


def flow_donor_exclusion():
    """Keep recorded medians fixed and omit all preparations of donor 2 together."""
    flow = tsv(BASE / "data/controls/tool_Hatje.tsv")
    flow = flow[flow.domain == "alt"]
    donor2 = flow.donor == "Donor2"
    assert donor2.sum() == 3 and (flow.loc[donor2, "flow_pct"] == 36.4).all()
    rows = []
    for exclude, frame in [(False, flow), (True, flow.loc[~donor2])]:
        flag = (frame.estimate_pct - frame.source_pct).abs() > 5
        delta = (frame.estimate_pct - frame.flow_pct).abs() - (frame.source_pct - frame.flow_pct).abs()
        rows.append({
            "exclude_donor2": exclude,
            "donors": frame.donor.nunique(),
            "preparations": len(frame),
            "flags": flag.sum(),
            "flagged_worse_gt5": (flag & (delta > 5)).sum(),
            "flagged_improved": (flag & (delta < 0)).sum(),
            "unflagged_worse_gt0": (~flag & (delta > 0)).sum(),
        })
    result = pd.DataFrame(rows)
    check(result.donors, [6, 5], "independent Hatje donors")
    check(result.preparations, [12, 9], "Hatje preparations")
    check(result["flags"], [5, 3], "RNA warnings")
    check(result.flagged_worse_gt5, [3, 2], "flagged error increases over five points")
    check(result.flagged_improved, [2, 1], "flagged improvements")
    check(result.unflagged_worse_gt0, [5, 4], "unflagged error increases")
    export(result, "hatje_flow_exclusion")


def verify_panels():
    cmd("reproduce_statistics.py")
    for name in ["statistical_annotations.tsv", "statistical_annotation_unit_differences.tsv"]:
        x = tsv(BASE / "results/statistical_check" / name)
        y = tsv(BASE / "figure_inputs" / name)
        assert list(x.columns) == list(y.columns) and x.shape == y.shape
        for column in x:
            check(x[column], y[column], name + "/" + column)
    pooled = tsv(BASE / "figure_inputs/sources/grid.tsv")
    for cohort, minimum in [("kaiser", 85.25), ("liu", 82.05)]:
        frame = pooled[pooled.cohort.str.lower() == cohort]
        assert len(frame) == frame["mask"].nunique() == 216
        check(100 * frame.negative_kept / frame.negative, frame.pct, cohort)
        assert round(frame.pct.min(), 2) == minimum
    print("Verified the seven paired comparisons and the external retention curves.")


def render_figures():
    os.environ["BENCHMARK_OUTPUT"] = str(BASE / "results")
    cmd("figures.py")
    panels = json.loads((BASE / "results/audit/panels.json").read_text(encoding="utf8"))
    assert len(panels) == 24 and len(list((BASE / "results/figures").glob("*.pdf"))) == 7
    for panel in panels:
        saved = BASE / "results/source_data" / panel["file"]
        assert len(tsv(saved)) == panel["rows"]


def run():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--figures", action="store_true", help="Render all main and supplementary figures"
    )
    parser.add_argument("--full", action="store_true", help="Require the full joint-count tables")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run without -O to enable numerical checks.")
    integrity()
    full = (DIR / "strata.tsv.gz").is_file()
    if args.full and not full:
        parser.error(
            "The joint counts are missing. Set BENCHMARK_DATA to the extracted data directory of Supplementary Software 1."
        )
    diagnostics()
    verify_panels()
    hatje, abc = retention_checks()
    flow_donor_exclusion()
    summary = dict(tests=7, figures=args.figures, joint_counts=full)
    if full:
        data, units = signature_table()
        tests = baselines(data)
        rows = grid(data)
        metric_test(tests)
        other_controls(data)
        verify_retention_strata(hatje, abc)
        summary.update(
            input_cells=int(units.input_cells.sum()),
            analysis_cells=int(units.analysis_cells.sum()),
            records=len(units),
            strata=len(data),
            anchor_rows=len(tests),
            fixed_grid_rows=rows,
        )
    else:
        print("Joint counts are separate. For sample and method checks, see README.md.")
        unpruned_retention(hatje)
    if args.figures:
        render_figures()
    DEST.mkdir(parents=True, exist_ok=True)
    (DEST / "checks.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf8")
    print(summary)


if __name__ == "__main__":
    run()
