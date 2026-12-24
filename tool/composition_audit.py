"""Measure how filtering and reassignment change a cell-type fraction."""

import argparse
import csv
import gzip
import json
from collections import Counter, defaultdict
from fractions import Fraction
from math import isclose
from pathlib import Path

CALLS = ("target", "other", "reject")
REFS = ("positive", "negative", "unknown")


def rate(numerator, denominator):
    """Return a percentage, or None for an empty denominator."""
    return 100 * numerator / denominator if denominator else None


def bounds(n, p, neg, h, k):
    """Compare h target calls among k retained cells with [p/n, 1 − neg/n].

    The reference counts can describe either the source or the retained cells.
    Compare integer products so that an estimate on either endpoint is inside.
    """
    if not (0 <= p <= n and 0 <= neg <= n - p and 0 <= h <= k):
        raise ValueError("Inconsistent cell counts")
    result = dict(
        lower=rate(p, n),
        upper=rate(n - neg, n),
        coverage_pct=rate(p + neg, n),
        width_pp=rate(n - p - neg, n),
        side="undefined",
        above_pp=None,
        gap_pp=None,
        labels_to_relax=None,
    )
    if not n or not k:
        return result
    high = h * n - (n - neg) * k
    low = p * k - h * n
    excess = max(high, low, 0)
    result.update(
        side="above" if high > 0 else "below" if low > 0 else "inside",
        above_pp=rate(high, n * k),
        gap_pp=rate(excess, n * k),
        labels_to_relax=(excess + k - 1) // k,
    )
    return result


def key(value):
    if not isinstance(value, str) or not value or value.strip() != value:
        raise ValueError("Expected a nonempty identifier without outer whitespace")
    return value


def choice(value, allowed):
    if value not in allowed:
        raise ValueError(f"Expected one of {', '.join(allowed)}, got {value!r}")
    return value


def add_observation(counts, group, initial, retained, final, weight):
    counts["n"] += weight
    counts["orig"] += weight * (initial == "target")
    counts["source_reject"] += weight * (initial == "reject")
    counts[group] += weight
    if not retained:
        counts["lost_" + group] += weight
        counts["lost_hits_" + group] += weight * (initial == "target")
        return
    counts["k"] += weight
    counts["h"] += weight * (final == "target")
    counts["fixed"] += weight * (initial == "target")
    counts["reject"] += weight * (final == "reject")
    counts["kept_" + group] += weight
    counts["called_" + group] += weight * (final == "target")
    counts["reject_" + group] += weight * (final == "reject")


def summarize_sample(sample, counts, has_reference, has_after):
    source, kept = counts["n"], counts["k"]
    initial, fixed, calls = counts["orig"], counts["fixed"], counts["h"]
    row = dict(
        sample=sample,
        n=source,
        k=kept,
        removed=source - kept,
        retained_pct=rate(kept, source),
        source_calls=initial,
        source_pct=rate(initial, source),
        fixed_calls=fixed,
        fixed_pct=rate(fixed, kept),
        calls=calls,
        estimate_pct=rate(calls, kept),
        source_reject=counts["source_reject"],
        reject=counts["reject"],
        reject_pct=rate(counts["reject"], kept),
        selection_pp=rate(fixed * source - initial * kept, source * kept),
        reclassification_pp=rate(calls - fixed, kept),
        shift_pp=rate(calls * source - initial * kept, source * kept),
        has_reference=has_reference,
        has_after=has_after,
    )
    if kept and not isclose(
        row["shift_pp"], row["selection_pp"] + row["reclassification_pp"], abs_tol=1e-10
    ):
        raise ArithmeticError("Selection and reassignment do not sum to the observed shift")
    if not has_reference:
        return row
    # Each excluded cell contributes (source fraction - original call) / kept.
    for group in REFS:
        total = counts[group]
        retained = counts["kept_" + group]
        removed = counts["lost_" + group] * initial - counts["lost_hits_" + group] * source
        row.update(
            {
                group: total,
                "kept_" + group: retained,
                "retention_" + group + "_pct": rate(retained, total),
                "reject_" + group: counts["reject_" + group],
                group + "_selection_pp": rate(removed, source * kept),
            }
        )
    if kept and not isclose(
        sum(row[g + "_selection_pp"] for g in REFS), row["selection_pp"], abs_tol=1e-9
    ):
        raise ArithmeticError("Reference classes do not account for the selection shift")
    tp, fp = counts["called_positive"], counts["called_negative"]
    row.update(
        source_unknown_pct=rate(counts["unknown"], source),
        kept_unknown_pct=rate(counts["kept_unknown"], kept),
        tp=tp,
        fp=fp,
        recovery_pct=rate(tp, counts["positive"]),
        conditional_recovery_pct=rate(tp, counts["kept_positive"]),
        fpr_pct=rate(fp, counts["kept_negative"]),
    )
    for prefix, n, tag in [("source", source, ""), ("kept", kept, "kept_")]:
        limits = bounds(n, counts[tag + "positive"], counts[tag + "negative"], calls, kept)
        row.update({prefix + "_" + k: v for k, v in limits.items()})
    return row


def summarize(
    rows,
    keep="keep",
    after=None,
    reference="reference",
    source="call",
    cell="cell",
    sample="sample",
):
    """Read each source cell once. A count can represent identical observations."""
    totals = defaultdict(Counter)
    keys = set()
    with_reference = None
    for i, r in enumerate(rows, 1):
        try:
            sid, cid = key(r[sample]), key(r[cell])
            if (sid, cid) in keys:
                raise ValueError("Duplicate sample and cell")
            keys.add((sid, cid))
            count = str(r.get("count", 1))
            if not count.isascii() or not count.isdigit() or int(count) < 1:
                raise ValueError("count must be a positive integer")
            has_ref = reference is not None and reference in r
            if with_reference is None:
                with_reference = has_ref
            if with_reference != has_ref:
                raise ValueError("Inconsistent reference column")
            group = choice(r[reference], REFS) if has_ref else "all"
            initial = choice(r[source], CALLS)
            retained = choice(str(r[keep]).lower(), ("true", "1", "false", "0")) in ("true", "1")
            final = choice(r[after], CALLS) if retained and after is not None else initial
            add_observation(totals[sid], group, initial, retained, final, int(count))
        except (KeyError, ValueError, TypeError) as exc:
            raise ValueError(f"Input row {i}: {exc}") from exc
    if not totals:
        raise ValueError("No cells supplied")
    return [
        summarize_sample(s, totals[s], with_reference, after is not None) for s in sorted(totals)
    ]


def index_samples(rows):
    by_sample = {}
    for row in rows:
        if row["sample"] in by_sample:
            raise ValueError("Duplicate summary sample")
        by_sample[row["sample"]] = row
    return by_sample


def paired_change(row, tag, acute, recovery):
    """Use exact fractions to preserve direction even for near-equal percentages."""
    change = None
    if recovery["k"] and acute["k"]:
        change = Fraction(recovery["calls"], recovery["k"]) - Fraction(acute["calls"], acute["k"])
    row[tag + "_pp"] = float(100 * change) if change is not None else None
    direction = "undefined"
    if change is not None:
        direction = "down" if change < 0 else "up" if change > 0 else "flat"
    row[tag + "_direction"] = direction
    metrics = ["selection_pp", "reclassification_pp"]
    if acute["has_reference"]:
        metrics.extend(g + "_selection_pp" for g in REFS)
    for metric in metrics:
        row[tag + "_" + metric] = recovery[metric] - acute[metric] if change is not None else None
    if acute["has_reference"]:
        for name in ("source_side", "kept_side", "source_gap_pp", "kept_gap_pp"):
            row[tag + "_acute_" + name] = acute[name]
            row[tag + "_recovery_" + name] = recovery[name]
    return change


def paired(first, second, links):
    """Compare two filters on ordered, non-overlapping pairs from the same source."""
    left, right = index_samples(first), index_samples(second)
    if left.keys() != right.keys():
        raise ValueError("Source sample sets differ")
    fields = ("n", "source_calls", "source_reject", "has_reference") + REFS
    for sample, values in left.items():
        if any(values.get(k) != right[sample].get(k) for k in fields):
            raise ValueError("Source counts differ between filters")
    result = []
    pairs = set()
    used = set()
    for link in links:
        pid, a, r = key(link["pair"]), key(link["acute"]), key(link["recovery"])
        if a == r or a in used or r in used or pid in pairs:
            raise ValueError("Repeated pair or sample")
        if a not in left or r not in left:
            raise ValueError("Pair sample absent")
        pairs.add(pid)
        used.update([a, r])
        row = dict(pair=pid, acute=a, recovery=r)
        initial = paired_change(row, "first", left[a], left[r])
        final = paired_change(row, "second", right[a], right[r])
        valid = initial is not None and final is not None
        ratio = abs(final / initial) if valid and initial else None
        row.update(
            shift_pp=float(100 * (final - initial)) if valid else None,
            absolute_amplitude_change_pp=float(100 * (abs(final) - abs(initial)))
            if valid
            else None,
            amplitude_ratio=float(ratio) if ratio is not None else None,
            compression_pct=float(100 * (1 - ratio)) if ratio is not None else None,
            same_direction=row["first_direction"] == row["second_direction"] if valid else None,
        )
        if left[a]["has_reference"]:
            row.update(
                source_change_lower_pp=left[r]["source_lower"] - left[a]["source_upper"],
                source_change_upper_pp=left[r]["source_upper"] - left[a]["source_lower"],
            )
        result.append(row)
    if not result:
        raise ValueError("No pairs supplied")
    return result


def records(path):
    path = Path(path)
    op = gzip.open if path.suffix == ".gz" else open
    sep = "\t" if ".tsv" in path.suffixes else ","
    with op(path, "rt", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, delimiter=sep)
        if not reader.fieldnames or len(set(reader.fieldnames)) != len(reader.fieldnames):
            raise ValueError("Header missing or duplicated")
        for r in reader:
            if None in r or None in r.values():
                raise ValueError(f"Unexpected field count at line {reader.line_num}")
            yield r


def output(rows, path):
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    p.add_argument("input")
    p.add_argument("--out", required=True)
    p.add_argument("--keep", default="keep")
    p.add_argument("--after")
    p.add_argument("--compare-keep")
    p.add_argument("--compare-after")
    p.add_argument("--pairs")
    p.add_argument("--rna-only", action="store_true")
    a = p.parse_args()
    if (a.pairs or a.compare_after) and not a.compare_keep:
        p.error("Need --compare-keep")
    dest = Path(a.out)
    if dest.exists() and not dest.is_dir():
        p.error("Output must be a directory")
    if dest.exists() and any(dest.iterdir()):
        p.error("Choose an empty output directory")
    ref = None if a.rna_only else "reference"
    x = summarize(records(a.input), a.keep, a.after, reference=ref)
    tables = {"first.csv": x}
    if a.compare_keep:
        y = summarize(records(a.input), a.compare_keep, a.compare_after, reference=ref)
        tables["second.csv"] = y
        if a.pairs:
            tables["paired.csv"] = paired(x, y, records(a.pairs))
    dest.mkdir(parents=True, exist_ok=True)
    for name, t in tables.items():
        output(t, dest / name)
    print(json.dumps({k: len(v) for k, v in tables.items()}))


if __name__ == "__main__":
    main()
