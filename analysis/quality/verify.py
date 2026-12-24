"""Independent checks of filter tabulations, fixed-label threshold contrast and integer bounds."""

import csv
import gzip
import hashlib
import json
import math
import statistics
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

W = Path(__file__).resolve().parent
ROOT = W.parent
out = W / (sys.argv[1] if len(sys.argv) > 1 else "results")


def H(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read(p):
    op = gzip.open if p.suffix == ".gz" else open
    with op(p, "rt", encoding="utf8", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def table(k):
    return list(read(out / (k + ".tsv")))


def save(name, rows):
    with (out / name).open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys(), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


manifest = json.loads((out / "run.json").read_text(encoding="utf8"))
summary = json.loads((out / "summary_checks.json").read_text(encoding="utf8"))
assert H(W / "PROTOCOL.md") == json.loads((W / "lock.json").read_text(encoding="utf8"))["protocol"]
for name, dig in manifest["inputs"].items():
    assert H(ROOT / name) == dig, name
for name, dig in summary["tables"].items():
    assert H(out / name) == dig, name
assert H(W / "summarise.py") == summary["summary_code_sha256"]
assert manifest["n_input"] == 621542 and manifest["n_anchor_checks"] == 1125
audit = table("audit_samples")
assert len(audit) == 75 and len(list((W / "native").glob("*.tsv.gz"))) == 75


def eq(a, b):
    assert abs(float(a) - float(b)) < 1e-7, (a, b)


def i(x):
    return int(float(x))


def checkbounds(r):
    if r["cohort"] == "hatje":
        return
    k = i(r["k"])
    c = i(r["called"])
    if k == 0:
        return
    q = Fraction(c, k)
    for name, suffix, count in [("src", "", "n"), ("kept", "_kept", "k")]:
        n = i(r[count])
        neg = i(r["negative" + suffix])
        pos = i(r["positive" + suffix])
        assert pos + neg + i(r["unknown" + suffix]) == n
        discrepancy = max(q * n - (n - neg), pos - q * n, Fraction(0))
        side = "above" if q * n > n - neg else "below" if q * n < pos else "inside"
        assert r[name + "_side"] == side
        eq(r[name + "_gap_pp"], 100 * discrepancy / n)
        assert i(r[name + "_labels_to_relax"]) == math.ceil(discrepancy)
        if name + "_outside_after_1pct" in r:
            for allowance in [1, 5, 10, 20]:
                delta = (neg if side == "above" else pos) * allowance // 100
                assert i(r[name + "_outside_after_" + str(allowance) + "pct"]) == int(
                    discrepancy > delta
                )


anchors = table("anchors")
for row in anchors:
    checkbounds(row)
ad = {(r["sample"], r["mask"], r["method"]): r for r in anchors if r["cohort"] == "kwok"}
P = ROOT / "benchmark"
pairs = list(read(ROOT / "studies/audit/kwok_acute_recovery_pairs.tsv"))
recoveries = {p["recovery_id"] for p in pairs}
assert len(recoveries) == len(pairs) == 9
gridcounts = Counter()
gridselected = {}
for r in read(out / "grid.tsv.gz"):
    checkbounds(r)
    gridcounts[r["cohort"], r["sample"], r["method"]] += 1
    if (
        r["cohort"] == "kwok"
        and r["method"] == "SingleR_fixed_source"
        and r["mask"].endswith("_u300_g200_hNone")
    ):
        gridselected[r["sample"], r["mask"]] = r
assert len(gridcounts) == 375 and set(gridcounts.values()) == {216}
assert len(gridselected) == 288
# A second implementation based on archived cell metadata and the old fixed labels.
focus = []
for sm in sorted({k[0] for k in ad}):
    key = "kwok__" + sm
    oldlab = {
        r["barcode"]: int(r["SingleR_pruned_provided_cell_set"] == "Neutrophils")
        for r in read(P / "R_results" / key / "SingleR.tsv.gz")
    }
    cnt = Counter()
    for cell in read(P / "inputs" / key / "cells.tsv.gz"):
        if int(cell["umi"]) < 300 or int(cell["detected_genes"]) < 200:
            continue
        mt = round(float(cell["mt_pct"]) * int(cell["umi"]) / 100)
        for limit in [5, 10, 15, 20, 25, None]:
            if limit is not None and 100 * mt > limit * int(cell["umi"]):
                continue
            cnt[limit, "k"] += 1
            cnt[limit, "called"] += oldlab[cell["barcode"]]
    for limit in [5, 10, 15, 20, 25, None]:
        r = gridselected[sm, f"m{limit}_u300_g200_hNone"]
        for v in ["k", "called"]:
            assert i(r[v]) == cnt[limit, v]
    native = list(read(W / "native" / (key + ".tsv.gz")))
    for mask in [
        "source",
        "primary",
        "alt",
        "alt_no_rr",
        "alt_common",
        "alt_no_rr_both",
        "alt_common_both",
        "mt_only",
        "genes_only",
        "alt_le10",
        "primary_lt10",
        "mad3",
    ]:
        f = Counter(r[mask] for r in native)
        x = ad[sm, mask, "SingleR_pruned"]
        assert (i(x["called"]), i(x["k"]), i(x["rejected"])) == (
            f["1"],
            len(native) - f["-2"],
            f["-1"],
        )
for limit in [5, 10, 15, 20, 25, None]:
    key = f"m{limit}_u300_g200_hNone"

    def rr(s):
        return gridselected[s, key]

    def frac(s):
        return Fraction(i(rr(s)["called"]), i(rr(s)["k"]))

    deltas = [100 * (frac(p["recovery_id"]) - frac(p["acute_id"])) for p in pairs]
    row = dict(
        mt_max="none" if limit is None else limit,
        valid_pairs=len(deltas),
        decreases=sum(x < 0 for x in deltas),
        change_pp=float(statistics.mean(deltas)),
        recovery_above=sum(rr(s)["src_side"] == "above" for s in recoveries),
        samples_above=sum(
            v["src_side"] == "above" for (s, m), v in gridselected.items() if m == key
        ),
    )
    (t,) = [
        r for r in table("grid_pairs") if r["mask"] == key and r["method"] == "SingleR_fixed_source"
    ]
    eq(row["change_pp"], t["delta_pp"])
    assert row["decreases"] == int(t["n_decrease"])
    focus.append(row)
save("fixed_mt_sweep.tsv", focus)
assert focus[2]["decreases"] == 9 and focus[2]["recovery_above"] == 6


def est(r):
    return Fraction(int(r["called"]), int(r["k"]))


joint = []
for mask in [
    "source",
    "primary",
    "alt",
    "alt_no_rr",
    "alt_no_rr_both",
    "alt_common",
    "alt_common_both",
    "mt_only",
    "genes_only",
    "primary_lt10",
    "alt_le10",
    "mad3",
]:
    ds = []
    bad = []
    margins = []
    for pair in pairs:
        ac = ad[pair["acute_id"], mask, "SingleR_pruned"]
        cv = ad[pair["recovery_id"], mask, "SingleR_pruned"]
        ds.append(100 * (est(cv) - est(ac)))
        upper = Fraction(i(cv["n"]) - i(cv["negative"]), i(cv["n"]))
        bad.append(est(cv) > upper)
        margins.append(float(100 * max(Fraction(0), est(cv) - upper)))
    (agg,) = [v for v in table("paired_summary") if v["group"] == "all" and v["mask"] == mask]
    eq(agg["native_pct_change"], statistics.mean(ds))
    joint.append(
        dict(
            mask=mask,
            mean_delta_pp=float(statistics.mean(ds)),
            n_decrease=sum(x < 0 for x in ds),
            n_recovery_above=sum(bad),
            n_decrease_and_recovery_above=sum(x < 0 and h for x, h in zip(ds, bad)),
            median_positive_part_upper_gap_pp=statistics.median(margins),
        )
    )
save("recovery_joint.tsv", joint)
report = dict(
    hashed_inputs=len(manifest["inputs"]),
    grid_count=sum(gridcounts.values()),
    original_anchor_rows=1125,
    kwok_grid_checks=288,
    kwok_native_sample_masks=576,
    table_count=len(summary["tables"]) + 2,
    control="integer bounds + Fraction contrasts + native cell status recount + archived cell validation",
    output_hashes={name: H(out / name) for name in ["fixed_mt_sweep.tsv", "recovery_joint.tsv"]},
    script_sha256=H(Path(__file__)),
    status="PASS",
)
(out / "independent_check.json").write_text(json.dumps(report, indent=2), encoding="utf8")
print(report)
