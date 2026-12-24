"""Summarize saved retention counts, preserving sample, donor and pair estimands."""

import json
import sys

import numpy as np
import pandas as pd
from analyse import GROUPS, STUDY_DIR, A, F, W, digest, pct, read, verify_protocol
from scipy import stats


def boot(v, rng):
    y = np.asarray(v, float)
    y = y[np.isfinite(y)]
    if len(y) < 5:
        return np.nan, np.nan
    return np.percentile(y[rng.integers(0, len(y), size=(10000, len(y)))].mean(axis=1), [2.5, 97.5])


def stats_units(df, out, rng):
    a = df[df["cohort"] != "hatje"].copy()
    a["above_pct"] = np.where(a.k == 0, np.nan, 100.0 * (a.src_side == "above"))
    a["below_pct"] = np.where(a.k == 0, np.nan, 100.0 * (a.src_side == "below"))
    a["kept_out_pct"] = np.where(a.k == 0, np.nan, 100.0 * (a.kept_side != "inside"))
    columns = [
        "above_pct",
        "below_pct",
        "kept_out_pct",
        "src_gap_pp",
        "positive_ret_pct",
        "negative_ret_pct",
        "unknown_ret_pct",
        "recovery_pct",
        "fpr_pct",
    ]
    keys = ["cohort", "method", "mask"]
    donors = a.groupby(keys + ["donor"], as_index=False)[columns].mean()
    donors.to_csv(out / "donor_means.tsv", sep="\t", index=False, float_format="%.10g")
    tmp = []
    for ids, z in donors.groupby(keys):
        row = dict(zip(keys, ids))
        row["donors"] = len(z)
        for col in columns:
            v = z[col].dropna()
            row[col + "_n"] = len(v)
            row[col] = v.mean()
            row[col + "_lower"], row[col + "_upper"] = boot(v, rng)
        tmp.append(row)
    pd.DataFrame(tmp).to_csv(out / "donor_summary.tsv", sep="\t", index=False, float_format="%.10g")


def paired(a, dec, pairs, out, rng):
    cols = [
        "source_pct",
        "fixed_pct",
        "native_pct",
        "positive_pp",
        "negative_pp",
        "unknown_pp",
        "selection_pp",
        "repruning_pp",
        "total_pp",
    ]
    d = dec[dec.cohort == "kwok"].set_index(["sample", "mask"], verify_integrity=True)
    result = []
    for x in pairs.itertuples():
        z = d.loc[x.recovery_id, cols] - d.loc[x.acute_id, cols]
        z.columns = [c + "_change" for c in z.columns]
        z = z.rename_axis("mask").reset_index()
        z["patient"] = x.patient_id
        z["same_batch"] = x.acute_batch == x.recovery_batch
        result.append(z)
    pc = pd.concat(result, ignore_index=True)
    for field in [
        "selection_pp_change",
        "repruning_pp_change",
        "native_pct_change",
        "positive_pp_change",
        "negative_pp_change",
        "unknown_pp_change",
    ]:
        v = pc[pc["mask"] == "primary"].set_index("patient")[field]
        pc[field + "_vs_primary"] = pc[field] - pc.patient.map(v)
    for suffix in ("", "_vs_primary"):
        assert np.allclose(
            pc["selection_pp_change" + suffix],
            sum(pc[c + "_pp_change" + suffix] for c in GROUPS),
            atol=1e-7,
            equal_nan=True,
        )
    assert np.allclose(
        pc["selection_pp_change_vs_primary"] + pc["repruning_pp_change_vs_primary"],
        pc["native_pct_change_vs_primary"],
        atol=1e-7,
        equal_nan=True,
    )
    pc.to_csv(out / "patient_decomposition.tsv", sep="\t", index=False, float_format="%.10g")
    rows = []
    for m, g in pc.groupby("mask"):
        for group, dd in [("all", g), ("same", g[g.same_batch]), ("different", g[~g.same_batch])]:
            row = {"mask": m, "group": group, "n_pairs": dd.native_pct_change.count()}
            row.update(dd.select_dtypes("number").mean().to_dict())
            for key in ("native_pct_change", "native_pct_change_vs_primary", "fixed_pct_change"):
                row[key + "_lo"], row[key + "_hi"] = boot(dd[key], rng)
            row["native_decrease"] = int((dd.native_pct_change < 0).sum())
            row["fixed_decrease"] = int((dd.fixed_pct_change < 0).sum())
            rows.append(row)
    pd.DataFrame(rows).to_csv(
        out / "paired_summary.tsv", sep="\t", index=False, float_format="%.10g"
    )
    used = a[a.stratum.isin(["paired_acute", "recovery"])]
    key = ["donor", "method", "mask"]
    fields = [
        "sample",
        "pct",
        "k",
        "src_lower",
        "src_upper",
        "kept_lower",
        "kept_upper",
        "src_side",
        "kept_side",
    ]
    both = used[used.stratum == "paired_acute"][key + fields].merge(
        used[used.stratum == "recovery"][key + fields],
        on=key,
        validate="one_to_one",
        suffixes=("_a", "_r"),
    )
    both["delta_pp"] = both.pct_r - both.pct_a
    both["delta_lower_pp"] = both.src_lower_r - both.src_upper_a
    both["delta_upper_pp"] = both.src_upper_r - both.src_lower_a
    both["same_batch"] = both.donor.isin(
        pairs.loc[pairs.acute_batch == pairs.recovery_batch, "patient_id"]
    )
    assert len(both) == 9 * 12 * 6 and ((both.delta_lower_pp < 0) & (both.delta_upper_pp > 0)).all()
    both.to_csv(out / "pair_methods.tsv", sep="\t", index=False, float_format="%.10g")
    take = both[both.method == A].merge(
        pc, left_on=["donor", "mask"], right_on=["patient", "mask"], validate="one_to_one"
    )
    assert np.allclose(take.native_pct_change, take.delta_pp, atol=1e-7)


def exceedances(df):
    groups = []
    for cohort in ("kwok", "plaque"):
        d = df[df.cohort == cohort]
        for key in (
            ["all", "paired", "recovery", "paired_acute", "other"] if cohort == "kwok" else ["all"]
        ):
            sub = (
                d
                if key == "all"
                else (
                    d[d.stratum.isin(["paired_acute", "recovery"])]
                    if key == "paired"
                    else d[d.stratum == key]
                )
            )
            for (method, mask), z in sub.groupby(["method", "mask"], sort=True):
                usable = z[z.k > 0]
                high = usable[usable.src_side == "above"]
                low = usable[usable.src_side == "below"]
                oo = usable[usable.src_side != "inside"]
                row = dict(
                    cohort=cohort,
                    group=key,
                    method=method,
                    mask=mask,
                    n_samples=len(z),
                    valid=len(usable),
                    n_donors=usable.donor.nunique(),
                    subjects_ever_above=high.donor.nunique(),
                    n=int(z.n.sum()),
                    k=int(z.k.sum()),
                    above=len(high),
                    below=len(low),
                    source_only=int((oo.kept_side == "inside").sum()),
                    kept_above=int((usable.kept_side == "above").sum()),
                    kept_below=int((usable.kept_side == "below").sum()),
                    median_gap_pp=usable.src_gap_pp.median(),
                    median_excess_if_above_pp=high.src_gap_pp.median() if len(high) else np.nan,
                    no_retained_neg=int((z.negative_kept == 0).sum()),
                )
                for e in (1, 5, 10, 20):
                    row[f"still_above_{e}"] = int(high[f"src_outside_after_{e}pct"].sum())
                    row[f"still_outside_{e}"] = int(oo[f"src_outside_after_{e}pct"].sum())
                for v in GROUPS:
                    row[v] = int(z[v].sum())
                    row[v + "_kept"] = int(z[v + "_kept"].sum())
                    row[v + "_ret_pct"] = pct(row[v + "_kept"], row[v])
                groups.append(row)
    return pd.DataFrame(groups)


def random_retention(df):
    # Finite population, conditioning on the empirical fixed labels, one margin at a time.
    fixed = df[df.method == F].copy()
    source = fixed[fixed["mask"] == "source"].set_index(["cohort", "sample"]).called
    fixed["n_target"] = pd.MultiIndex.from_frame(fixed[["cohort", "sample"]]).map(source)
    ok = fixed.k > 0
    sub = fixed[ok]
    for level, name in ((0.025, "lower"), (0.975, "upper")):
        vals = stats.hypergeom.ppf(level, sub.n, sub.n_target, sub.k)
        fixed.loc[ok, name + "_calls"] = vals
        fixed.loc[ok, name + "_pct"] = 100 * vals / sub.k
    fixed["outside"] = np.where(
        ~ok,
        np.nan,
        ((fixed.called < fixed.lower_calls) | (fixed.called > fixed.upper_calls)).astype(float),
    )
    return fixed[
        [
            "cohort",
            "sample",
            "donor",
            "stratum",
            "mask",
            "n",
            "n_target",
            "k",
            "called",
            "pct",
            "lower_calls",
            "upper_calls",
            "lower_pct",
            "upper_pct",
            "outside",
        ]
    ]


def flow_table(a, out):
    h = a[a.cohort == "hatje"].copy()
    base = h[h["mask"] == "source"].set_index(["sample", "method"]).abs_error_pp
    h["change_abs_error_pp"] = h.abs_error_pp - pd.MultiIndex.from_frame(
        h[["sample", "method"]]
    ).map(base)
    rows = []
    for exclude in [False, True]:
        keep = h[h.donor != "Donor2"] if exclude else h
        t = keep.groupby(["tissue", "tech", "mask", "method"], as_index=False).agg(
            n_donors=("donor", "nunique"),
            n_valid=("pct", "count"),
            MAE_pp=("abs_error_pp", "mean"),
            signed_error_pp=("signed_error_pp", "mean"),
            change_MAE_pp=("change_abs_error_pp", "mean"),
        )
        t["exclude_donor2"] = exclude
        rows.append(t)
    tab = pd.concat(rows, ignore_index=True)
    tab.to_csv(out / "hatje_flow.tsv", sep="\t", index=False, float_format="%.10g")
    chk = tab[
        (~tab.exclude_donor2)
        & (tab.tissue == "RBCdepl")
        & (tab.tech == "Parse")
        & (tab.method == A)
    ].set_index("mask")
    assert [round(chk.loc[k, "MAE_pp"], 2) for k in ("source", "primary", "alt")] == [
        4.63,
        25.04,
        10.27,
    ]


def grid_summary(out):
    g = pd.read_csv(out / "grid.tsv.gz", sep="\t", low_memory=False)
    keys = ["cohort", "mask", "method", "mt_max", "umi_min", "gene_min", "gene_max"]
    assert not g.duplicated(["cohort", "mask", "method", "sample"]).any()
    g["above"] = (g.src_side == "above").astype(float).where((g.cohort != "hatje") & (g.k > 0))
    g["below"] = (g.src_side == "below").astype(float).where((g.cohort != "hatje") & (g.k > 0))
    b = g[g.cohort != "hatje"]
    v = b.groupby(keys + ["donor"], as_index=False, dropna=False).agg(
        above=("above", "mean"),
        below=("below", "mean"),
        mean_gap=("src_gap_pp", "mean"),
        est=("pct", "mean"),
        positive_retention=("positive_ret_pct", "mean"),
        negative_retention=("negative_ret_pct", "mean"),
        retention=("retained_pct", "mean"),
    )
    summary = v.groupby(keys, as_index=False, dropna=False).agg(
        donors=("donor", "size"),
        eligible=("est", "count"),
        above_fraction=("above", "mean"),
        below_fraction=("below", "mean"),
        gap_pp=("mean_gap", "mean"),
        positive_ret_pct=("positive_retention", "mean"),
        negative_ret_pct=("negative_retention", "mean"),
        valid_negative_ret=("negative_retention", "count"),
        total_ret_pct=("retention", "mean"),
    )
    summary.to_csv(out / "grid_donor_summary.tsv", sep="\t", index=False, float_format="%.10g")
    hv = (
        g[g.cohort == "hatje"]
        .groupby(keys + ["tissue", "tech"], as_index=False, dropna=False)
        .agg(
            donors=("donor", "nunique"), eligible=("pct", "count"), mae_pp=("abs_error_pp", "mean")
        )
    )
    hv.to_csv(out / "grid_flow.tsv", sep="\t", index=False, float_format="%.10g")
    u = g[g.stratum.isin(["paired_acute", "recovery"])]
    v = u.pivot(index=["mask", "method", "donor"], columns="stratum", values="pct").reset_index()
    v["delta_pp"] = v.recovery - v.paired_acute
    summ = v.groupby(["mask", "method"], as_index=False).agg(
        n_valid=("delta_pp", "count"),
        n_decrease=("delta_pp", lambda z: int((z < 0).sum())),
        delta_pp=("delta_pp", "mean"),
    )
    assert len(summ) == 216 * 5
    summ.to_csv(out / "grid_pairs.tsv", sep="\t", index=False, float_format="%.10g")


def run(out):
    audit = json.loads((out / "run.json").read_text(encoding="utf8"))
    for key, sha in audit["output_sha256"].items():
        assert digest(out / key) == sha
    a = pd.read_csv(out / "anchors.tsv", sep="\t", low_memory=False)
    d = pd.read_csv(out / "decomposition.tsv", sep="\t")
    pairs = read(STUDY_DIR / "kwok_acute_recovery_pairs.tsv")
    rng = np.random.default_rng(241226)
    paired(a, d, pairs, out, rng)
    stats_units(a, out, rng)
    exc = exceedances(a)
    exc.to_csv(out / "scope_summary.tsv", sep="\t", index=False, float_format="%.10g")
    flow_table(a, out)
    random_retention(a).to_csv(
        out / "random_retention.tsv", sep="\t", index=False, float_format="%.10g"
    )
    grid_summary(out)
    verify_protocol()
    summary = {
        "summary_code_sha256": digest(W / "summarise.py"),
        "bootstrap_draws": 10000,
        "seed": 241226,
        "tables": {p.name: digest(p) for p in sorted(out.glob("*.tsv*"))},
    }
    (out / "summary_checks.json").write_text(json.dumps(summary, indent=2), encoding="utf8")
    print("Verified", len(summary["tables"]), "tables")


if __name__ == "__main__":
    run(W / (sys.argv[1] if len(sys.argv) > 1 else "results"))
