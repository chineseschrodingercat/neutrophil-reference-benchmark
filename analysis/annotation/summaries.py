"""Pooled counts, paired assessments and independent-unit descriptive summaries."""

import sys

import numpy as np
import pandas as pd
from common import STUDY_DIR, O, rd, seed, write


def combine(ds, part="metrics.tsv.gz"):
    return pd.concat([rd(O / f"{ds}{ext}_{part}") for ext in ("", "_CTref")], ignore_index=True)


def stats(y, rng):
    v = np.asarray(y, float)
    v = v[np.isfinite(v)]
    if not len(v):
        return [0, np.nan, np.nan, np.nan]
    if len(v) < 5:
        return [len(v), v.mean(), np.nan, np.nan]
    if np.all(v == v[0]):
        return [len(v), v.mean(), v[0], v[0]]
    lo, hi = np.quantile(
        v[rng.integers(0, len(v), size=(10000, len(v)))].mean(axis=1), [0.025, 0.975]
    )
    return [len(v), v.mean(), lo, hi]


def unit_stats(x, cols, keys, filename):
    rng = np.random.default_rng(seed)
    unit = x.groupby(keys + ["subject"], dropna=False, as_index=False)[cols].mean()
    rows = []
    for group, d in unit.groupby(keys, sort=True, dropna=False):
        rec = dict(zip(keys, group))
        rec["n_subjects"] = len(d)
        for key in cols:
            n, avg, lo, hi = stats(d[key], rng)
            rec[key + "_n"] = n
            rec[key + "_avg"] = avg
            rec[key + "_lo"] = lo
            rec[key + "_hi"] = hi
        rows.append(rec)
    write(unit, O / (filename + "_by_unit.tsv.gz"))
    write(pd.DataFrame(rows), O / (filename + "_unit_summary.tsv"))


def pct(u, n):
    return 100 * u / n.replace(0, np.nan)


def pool(x, keys):
    z = x.groupby(keys, dropna=False)
    y = z[
        [
            "n",
            "k",
            "P",
            "N",
            "U",
            "Pk",
            "Nk",
            "Uk",
            "h",
            "reject",
            "tp",
            "fp",
            "reject_pos",
            "reject_neg",
            "above",
            "below",
            "kept_above",
            "kept_below",
        ]
    ].sum()
    y["samples"] = z.size()
    y["units"] = z.subject.nunique()
    for name, col, minimum in [
        ("valid_P", "P", 1),
        ("valid_N", "Nk", 1),
        ("P20", "P", 20),
        ("N20", "Nk", 20),
    ]:
        y[name + "_samples"] = (
            x[x[col] >= minimum].groupby(keys, dropna=False).size().reindex(y.index, fill_value=0)
        )
        y[name + "_subjects"] = (
            x[x[col] >= minimum]
            .groupby(keys, dropna=False)
            .subject.nunique()
            .reindex(y.index, fill_value=0)
        )
    for k, a, b in [
        ("recovery", "tp", "P"),
        ("conditional", "tp", "Pk"),
        ("fpr", "fp", "Nk"),
        ("pos_ret", "Pk", "P"),
        ("neg_ret", "Nk", "N"),
        ("unknown_ret", "Uk", "U"),
        ("total_ret", "k", "n"),
        ("call_pct", "h", "k"),
        ("reject_pct", "reject", "k"),
    ]:
        y[k] = pct(y[a], y[b])
    return y.reset_index()


def report(ds):
    d = combine(ds)
    assert not d.duplicated(["sample", "gate", "method", "domain"]).any()
    for typ in ["above", "below"]:
        d[typ] = d.src_side == typ
        d["kept_" + typ] = d.kept_side == typ
    d["reject_rate"] = pct(d.reject, d.k)
    d["rec20"] = d.recovery.where(d.P >= 20)
    d["fpr20"] = d.fpr.where(d.Nk >= 20)
    fields = [
        "rate",
        "reject_rate",
        "pos_ret",
        "neg_ret",
        "recovery",
        "conditional",
        "fpr",
        "rec20",
        "fpr20",
        "src_gap",
        "kept_gap",
    ]
    keys = ["gate", "method", "domain"]
    if ds == "Hatje":
        res = []
        for exclude in [False, True]:
            z = d[d.subject != "Donor2"] if exclude else d
            agg = z.groupby(["tissue", "technology", "domain", "method"], as_index=False).agg(
                n_units=("subject", "nunique"),
                n_valid=("rate", "count"),
                mae=("mae", "mean"),
                mean_est=("rate", "mean"),
                ref=("flow_pct", "mean"),
            )
            agg["exclude_donor2"] = exclude
            res.append(agg)
        write(pd.concat(res), O / "Hatje_flow_summary.tsv")
        return
    pools = [pool(d, keys).assign(subset="all")]
    unit_stats(d, fields, keys, ds)
    if ds == "Liu":
        u = d[~d.late]
        pools.append(pool(u, keys).assign(subset="exclude_known_late"))
        unit_stats(
            u[
                u.gate.isin(["primary", "dualTB", "dsb35", "heldout"])
                & u.domain.isin(["source", "primary", "alt"])
            ],
            fields,
            keys,
            "Liu_no_late",
        )
    write(pd.concat(pools), O / (ds + "_pooled.tsv"))
    write(pool(d, keys + ["batch"]), O / (ds + "_by_batch.tsv"))
    if ds.startswith("Kaiser"):
        a = combine(ds, "antigen.tsv")
        slices = []
        for key, v in [("all", a), ("supported20", a[a.both20])]:
            q = v.copy()
            q["support"] = key
            slices.append(q)
        unit_stats(
            pd.concat(slices),
            ["clr_combo", "clr15", "clr16", "clr3", "clr10"],
            ["support", "method", "domain"],
            ds + "_antigen",
        )
        bybatch = a.groupby(["batch", "method", "domain"], as_index=False).agg(
            n_aliases=("subject", "nunique"),
            n_valid=("clr_combo", "count"),
            n_both20=("both20", "sum"),
            combo=("clr_combo", "mean"),
            cd15=("clr15", "mean"),
            cd16=("clr16", "mean"),
            cd3=("clr3", "mean"),
        )
        write(bybatch, O / (ds + "_antigen_by_library.tsv"))
    if ds == "Abc":
        a = combine(ds, "subtypes.tsv")
        z = a[a.subtype.isin(["kineNK", "toxiNK", "matureN"])].copy()
        z["source"] = np.where(z["sample"].str.contains("BM"), "BM", "PB")
        tab = z.groupby(["method", "domain", "source", "subtype"], as_index=False).agg(
            n=("n", "sum"),
            k=("k", "sum"),
            called=("calls", "sum"),
            rejected=("rejected", "sum"),
            aliases=("subject", "nunique"),
        )
        write(tab, O / "Abc_subtype_transfer.tsv")
    if ds == "Kwok":
        p = rd(STUDY_DIR / "audit/kwok_acute_recovery_pairs.tsv")
        out = []
        for t in p.itertuples():
            a = d[d["sample"] == t.acute_id]
            b = d[d["sample"] == t.recovery_id]
            z = a[keys + ["rate", "src_side"]].merge(
                b[keys + ["rate", "src_side"]],
                on=keys,
                suffixes=("_a", "_r"),
                validate="one_to_one",
            )
            z["pair"] = t.patient_id
            z["same_batch"] = t.acute_batch == t.recovery_batch
            z["change"] = z.rate_r - z.rate_a
            z["decrease"] = z.change < 0
            z["recovery_above"] = z.src_side_r == "above"
            z["concurrent"] = z.decrease & z.recovery_above
            out.append(z)
        dd = pd.concat(out)
        write(dd, O / "Kwok_patient_pairs.tsv")
        tabs = []
        for group, z in [
            ("all", dd),
            ("same", dd[dd.same_batch]),
            ("different", dd[~dd.same_batch]),
        ]:
            t = z.groupby(keys, as_index=False).agg(
                n_valid=("change", "count"),
                decreases=("decrease", "sum"),
                mean_pp=("change", "mean"),
                recovery_above=("recovery_above", "sum"),
                both=("concurrent", "sum"),
            )
            t["stratum"] = group
            tabs.append(t)
        write(pd.concat(tabs), O / "Kwok_pairs_summary.tsv")
    print(ds, "PASS", len(d), flush=True)


if __name__ == "__main__":
    for key in sys.argv[1:]:
        report(key)
