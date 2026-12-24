"""Rebuild comparisons from exact joint count signatures, independently of the annotation runners.
Does not read source RNA matrices, refit an annotation model or apply new thresholds."""

import itertools
import os
from pathlib import Path

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"
import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parent
DIR = Path(os.environ.get("BENCHMARK_DATA", BASE / "data"))
DEST = BASE / "results" / "metrics"


def tsv(file, **kwargs):
    return pd.read_csv(file, sep="\t", low_memory=False, **kwargs)


def export(x, k):
    DEST.mkdir(exist_ok=True, parents=True)
    x.to_csv(DEST / (k + ".tsv"), sep="\t", index=False, float_format="%.12g")


def side(n, p, q, h, k):
    return np.select(
        [k == 0, h * n > k * (n - q), h * n < k * p],
        ["undefined", "above", "below"],
        default="inside",
    )


def check(observed, expected, label):
    v = np.asarray(observed)
    w = np.asarray(expected)
    if v.dtype.kind in "USO" or w.dtype.kind in "USO":
        ok = (v == w) | (pd.isna(v) & pd.isna(w))
    else:
        ok = np.isclose(v, w, atol=1e-7, rtol=1e-8, equal_nan=True)
    if not np.all(ok):
        r = int(np.flatnonzero(~ok)[0])
        raise AssertionError(
            (
                label,
                "row",
                r,
                np.broadcast_to(v, np.shape(ok))[r],
                np.broadcast_to(w, np.shape(ok))[r],
            )
        )


def signature_table():
    units = tsv(DIR / "units.tsv")
    data = tsv(DIR / "strata.tsv.gz")
    assert not units.duplicated(["cohort", "sample"]).any() and len(units) == 192
    assert data["count"].sum() == 907870 and len(data) == 25112 and data["count"].min() >= 1

    def sums(d):
        return d.groupby(["cohort", "sample"])["count"].sum()

    u = units.set_index(["cohort", "sample"]).sort_index()
    assert sums(data).equals(u.input_cells)
    z = data[data.analysis == 1].copy()
    assert sums(z).equals(u.analysis_cells)
    assert not (data.loc[data.cohort != "Hatje", "analysis"] == 0).any()
    # ABC has no recorded mitochondrial genes. No mitochondrial grid is applied there.
    z["primary"] = (z.umi_floor >= 300) & (z.gene_floor >= 200) & (z.mt_first_cap <= 20)
    z["alt"] = (z.gene_floor >= 100) & (z.gene_ceiling <= 2500) & (z.mt_lt10 != 0)
    z["source"] = True
    for key in ("primary", "alt"):
        assert (z[key] == (z["SR_" + key] != -2)).all()
    return z, units


M = [
    "M4",
    "CTLow",
    "CTHigh",
    "SingleR_raw",
    "SingleR_fixed",
    "SingleR",
    "Seurat",
    "scANVI",
    "ScType",
    "SCN",
    "CTref",
]
old = {
    "M4_anchor": "M4",
    "CellTypist_Low": "CTLow",
    "CellTypist_High": "CTHigh",
    "SingleR_fixed_source": "SingleR_fixed",
    "SingleR_raw": "SingleR_raw",
}


def gate_names(ds):
    return {
        "Hatje": ["flow"],
        "KaiserRecon": ["primary", "pooled99"],
        "Liu": ["primary", "dualTB"],
    }.get(ds, ["primary"])


def gate_col(name):
    return "reference" if name in ("flow", "primary") else "supplemental"


def filt_matrix(z):
    sm = z.mt_first_cap.to_numpy()
    u = z.umi_floor.to_numpy()
    g = z.gene_floor.to_numpy()
    high = z.gene_ceiling.to_numpy()
    masks = []
    keys = []
    for mt, a, b, c in itertools.product(
        [None, 5, 10, 15, 20, 25], [None, 100, 300, 500], [100, 200, 300], [None, 2500, 5000]
    ):
        keys.append(f"m{mt}_u{a}_g{b}_h{c}")
        masks.append((sm <= (mt or 99)) & (u >= (a or 0)) & (g >= b) & (high <= (c or 9999)))
    assert len(set(keys)) == 216
    return np.array(masks, dtype=np.int64), keys


def counts(x, gate, models, masks):
    w = x["count"].to_numpy(dtype=np.int64)
    p = (x[gate_col(gate)] == "positive").to_numpy()
    q = (x[gate_col(gate)] == "negative").to_numpy()
    n = w.sum()
    P = (p * w).sum()
    N = (q * w).sum()
    calls = x[models].to_numpy()
    y = calls == 1
    r = calls == -1
    assert not (r & y).any()
    kept = masks * w[None, :]
    k = kept.sum(axis=1)
    pk = kept @ p
    nk = kept @ q
    out = dict(n=n, P=P, N=N, U=n - P - N, k=k, Pk=pk, Nk=nk, Uk=k - pk - nk)
    for f, a in [
        ("h", y),
        ("reject", r),
        ("tp", y & p[:, None]),
        ("fp", y & q[:, None]),
        ("reject_pos", r & p[:, None]),
        ("reject_neg", r & q[:, None]),
    ]:
        out[f] = kept @ a
    return out


def baselines(data):
    out = []
    for (ds, s), z in data.groupby(["cohort", "sample"]):
        for gate in gate_names(ds):
            for mask in ["source", "primary", "alt"]:
                which = [
                    ("SingleR_fixed" if mask == "source" else "SR_" + mask) if a == "SingleR" else a
                    for a in M
                ]
                c = counts(z, gate, which, z[mask].to_numpy(dtype=np.int64)[None, :])
                for j, method in enumerate(M):
                    row = dict(dataset=ds, sample=s, gate=gate, method=method, domain=mask)
                    for k, v in c.items():
                        row[k] = int(v if np.ndim(v) == 0 else v[0] if np.ndim(v) == 1 else v[0, j])
                    out.append(row)
    a = pd.DataFrame(out)
    a["src_side"] = side(a.n, a.P, a.N, a.h, a.k)
    a["kept_side"] = side(a.k, a.Pk, a.Nk, a.h, a.k)
    a["rate"] = 100 * a.h / a.k.replace(0, np.nan)
    ref = []
    for ds in sorted(data.cohort.unique()):
        for suffix in ("", "_CTref"):
            x = tsv(DIR / "annotation" / (ds + suffix + "_metrics.tsv.gz"))
            ref.append(
                x[
                    x.gate.isin(gate_names(ds))
                    & x.method.isin(M)
                    & x.domain.isin(["source", "primary", "alt"])
                ]
            )
    b = pd.concat(ref, ignore_index=True)
    keys = ["dataset", "sample", "gate", "method", "domain"]
    both = a.merge(b, on=keys, suffixes=("", "_ref"), validate="one_to_one")
    assert len(a) == len(b) == len(both)
    for k in a:
        if k not in keys:
            check(both[k], both[k + "_ref"], k)
    export(a, "sample_counts")
    print("Verified source, primary and alternative rows", len(a), flush=True)
    return a


def grid(data):
    remap = dict(
        positive="P",
        negative="N",
        unknown="U",
        positive_kept="Pk",
        negative_kept="Nk",
        unknown_kept="Uk",
        called="h",
        rejected="reject",
        rejected_pos="reject_pos",
        rejected_neg="reject_neg",
    )
    fields = "sample mask n k positive negative unknown positive_kept negative_kept unknown_kept method called rejected tp fp rejected_pos rejected_neg src_side kept_side".split()
    g1 = tsv(DIR / "quality/grid.tsv.gz", usecols=fields + ["cohort"])
    g1["dataset"] = g1.cohort.str.capitalize()
    g1["gate"] = np.where(g1.cohort == "hatje", "flow", "primary")
    g1["method"] = g1.method.map(old)
    g2 = tsv(DIR / "annotation/external_qc_grid.tsv.gz", usecols=fields + ["dataset", "gate"])
    truth = pd.concat([g1, g2], ignore_index=True).rename(columns=remap)
    assert len(truth) == 482760 and truth.method.notna().all()
    ds_sample = {(cohort, sample): x for (cohort, sample), x in data.groupby(["cohort", "sample"])}
    nrows = 0
    summary = []
    for (ds, sample, gate), sub in truth.groupby(["dataset", "sample", "gate"], sort=False):
        z = ds_sample[(ds, sample)]
        models = sorted(sub.method.unique())
        masks, keys = filt_matrix(z)
        assert len(sub) == len(models) * 216
        idx = pd.MultiIndex.from_product([keys, models], names=["mask", "method"])
        q = sub.set_index(["mask", "method"]).loc[idx]
        r = counts(z, gate, models, masks)
        for f, v in r.items():
            if ds == "Hatje" and f not in ("n", "k", "h", "reject"):
                continue
            if np.ndim(v) == 1:
                v = np.repeat(v, len(models))
            if np.ndim(v) == 2:
                v = v.reshape(-1)
            check(v, q[f], (ds, sample, gate, f))
        if ds != "Hatje":
            check(side(q.n, q.P, q.N, q.h, q.k), q.src_side, (ds, sample, gate, "source interval"))
            check(
                side(q.k, q.Pk, q.Nk, q.h, q.k),
                q.kept_side,
                (ds, sample, gate, "retained interval"),
            )
        nrows += len(sub)
        summary.append(
            pd.DataFrame(
                dict(
                    cohort=ds,
                    sample=sample,
                    gate=gate,
                    mask=keys,
                    n=r["n"],
                    k=r["k"],
                    P=r["P"],
                    N=r["N"],
                    Pk=r["Pk"],
                    Nk=r["Nk"],
                )
            )
        )
    assert nrows == len(truth)
    res = pd.concat(summary, ignore_index=True)
    pool = res.groupby(["cohort", "gate", "mask"], as_index=False)[
        ["n", "k", "P", "N", "Pk", "Nk"]
    ].sum()
    pool["negative_retained_pct"] = 100 * pool.Nk / pool.N.replace(0, np.nan)
    for cohort, gate, minimum in [("KaiserRecon", "pooled99", 85.25), ("Liu", "dualTB", 82.05)]:
        x = pool[(pool.cohort == cohort) & (pool.gate == gate)]
        assert len(x) == 216 and round(x.negative_retained_pct.min(), 2) == minimum
    export(pool, "fixed_grid")
    print("Verified saved fixed-label grid rows", nrows, flush=True)
    return nrows


if __name__ == "__main__":
    x, u = signature_table()
    c = baselines(x)
    n = grid(x)
