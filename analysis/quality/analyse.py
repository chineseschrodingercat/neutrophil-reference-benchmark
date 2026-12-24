"""Local input verification and controlled selection experiments. See PROTOCOL.md."""

import argparse
import datetime
import hashlib
import itertools
import json
import os
import platform
import sys
import time
from pathlib import Path

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
import numpy as np
import pandas as pd
import scipy
from scipy import sparse

W = Path(__file__).resolve().parent
ROOT = W.parent
P = ROOT / "benchmark"
STUDY_DIR = ROOT / "studies/audit"
T = P / "tables"
REF = ROOT / "depth/reference/BlueprintEncodeData.rds"
COMMON = ["MT-" + s for s in "ATP6 CO1 CO2 CO3 CYB ND1 ND2 ND3 ND4 ND4L ND5 ND6".split()]
ANCHOR = {"source": "provided_cell_set", "primary": "frozen_QC", "alt": "alternative_QC"}
F = "SingleR_fixed_source"
A = "SingleR_pruned"
RAW = "SingleR_raw"
CT = ("CellTypist_Low", "CellTypist_High")
GROUPS = ("positive", "negative", "unknown")
checks = {}


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def track(path):
    key = path.relative_to(ROOT).as_posix()
    if key not in checks:
        checks[key] = digest(path)
    return path


def read(path, **kwargs):
    return pd.read_csv(track(path), sep="\t", **kwargs)


def sumat(x, indices):
    return np.asarray(x[indices, :].sum(axis=0)).ravel().astype(np.int64)


def vec(a):
    return np.asarray(a)


def qty(x):
    return int(np.count_nonzero(x))


def pct(a, b):
    return 100.0 * a / b if b else np.nan


def mad_filter(v, high):
    center = np.median(v)
    mad = 1.4826 * np.median(np.abs(v - center))
    ok = (
        np.ones(len(v), bool)
        if mad == 0
        else ((v <= center + 3 * mad) if high else (v >= center - 3 * mad))
    )
    return ok, float(mad)


def aligned(d, bar):
    assert d.barcode.is_unique and len(d) == len(bar)
    out = d.set_index("barcode").loc[bar]
    assert np.array_equal(out.index, bar)
    return out


def masks(u, ng, mt, rr, cm):
    gene = (ng >= 100) & (ng <= 2500)
    main = (u >= 300) & (ng >= 200)
    a, ma = mad_filter(np.log1p(u), False)
    b, mb = mad_filter(np.log1p(ng), False)
    c, mc = mad_filter(100 * mt / np.maximum(u, 1), True)
    mm = {
        "source": np.ones(len(u), bool),
        "primary": main & (5 * mt <= u),
        "alt": gene & (10 * mt < u),
        "alt_no_rr": gene & (10 * (mt - rr) < u),
        "alt_no_rr_both": gene & (10 * (mt - rr) < u - rr),
        "alt_common": gene & (10 * cm < u),
        "alt_common_both": gene & (10 * cm < u - mt + cm),
        "mt_only": 10 * mt < np.maximum(u, 1),
        "genes_only": gene,
        "alt_le10": gene & (10 * mt <= u),
        "primary_lt10": main & (10 * mt < u),
        "mad3": a & b & c,
    }
    return mm, (ma, mb, mc)


def grid(u, ng, mt):
    for cap, lo, g, hi in itertools.product(
        (None, 5, 10, 15, 20, 25), (None, 100, 300, 500), (100, 200, 300), (None, 2500, 5000)
    ):
        keep = ng >= g
        if lo is not None:
            keep &= u >= lo
        if hi is not None:
            keep &= ng <= hi
        if cap is not None:
            keep &= 100 * mt <= cap * u
        yield (
            f"m{cap}_u{lo}_g{g}_h{hi}",
            keep,
            dict(mt_max=cap, umi_min=lo, gene_min=g, gene_max=hi),
        )


def limits(z, where, nt, nn, h, k, stress):
    """Bounds for given target universe. Integer products avoid floating point ties."""
    n = nt + nn[0] + nn[1]  # negative, unknown
    nneg = nn[0]
    lo = pct(nt, n)
    hi = pct(n - nneg, n)
    if n * k:
        high = h * n - (n - nneg) * k
        low = nt * k - h * n
        excess = max(0, high, low)
        violation = "above" if high > 0 else ("below" if low > 0 else "inside")
        needed = (excess + k - 1) // k
        nn0 = nneg if high > 0 else (nt if low > 0 else 0)
    else:
        high = low = needed = nn0 = np.nan
        violation = "undefined"
    fields = dict(
        lower=lo,
        upper=hi,
        side=violation,
        gap_pp=(100 * max(high, low, 0) / (n * k) if k * n else np.nan),
        above_pp=pct(h, k) - hi,
        labels_to_relax=needed,
        share_to_relax_pct=pct(needed, nn0),
    )
    if stress:
        for err in (1, 5, 10, 20):
            fields[f"outside_after_{err}pct"] = int(needed > nn0 * err // 100) if n * k else np.nan
    z.update({where + "_" + key: val for key, val in fields.items()})


def one_scope(meta, keep, calls, rejections, mask_name, extra):
    """All inputs are already in the estimand's population, including Hatje nonplatelet."""
    src = meta["src"]
    n = meta["n"]
    k = qty(keep)
    co = meta["groups"]
    protein = meta["protein"]
    out = dict(**src, mask=mask_name, **extra, n=n, k=k, retained_pct=pct(k, n))
    counts = []
    for g, ix in co.items():
        tot = meta["counts"][g]
        nk = qty(keep & ix)
        counts.append(nk)
        out[g] = tot
        out[g + "_kept"] = nk
        out[g + "_ret_pct"] = pct(nk, tot)
    for method, y in calls.items():
        sel = keep & y
        h = qty(sel)
        rej = rejections[method]
        row = dict(**out, method=method, called=h, rejected=qty(keep & rej), pct=pct(h, k))
        if protein:
            pos, neg, unk = co.values()
            tp = qty(sel & pos)
            fp = qty(sel & neg)
            row.update(
                tp=tp,
                fp=fp,
                recovery_pct=pct(tp, meta["counts"]["positive"]),
                conditional_recovery_pct=pct(tp, counts[0]),
                fpr_pct=pct(fp, counts[1]),
                rejected_pos=qty(keep & pos & rej),
                rejected_neg=qty(keep & neg & rej),
            )
            sp, sn, su = meta["counts"].values()
            limits(row, "src", sp, (sn, su), h, k, not extra)
            limits(row, "kept", counts[0], counts[1:], h, k, not extra)
        else:
            row["signed_error_pp"] = row["pct"] - src["flow_pct"]
            row["abs_error_pp"] = abs(row["signed_error_pp"])
        yield row


def verify_anchors(rows, met, hat):
    out = 0
    for r in rows:
        if r["mask"] not in ANCHOR or r["method"] == F:
            continue
        orig = ANCHOR[r["mask"]]
        if r["cohort"] == "hatje":
            v = hat.loc[r["sample"], orig, r["method"]]
            assert (r["k"], r["called"], r["rejected"]) == (
                v.eligible,
                v.neutrophil_called,
                v.rejected,
            )
            assert np.isclose(r["pct"], v.estimate_percent, atol=1e-8, rtol=0, equal_nan=True)
            assert np.isclose(r["flow_pct"], v.flow_percent)
        else:
            v = met.loc[r["cohort"], r["sample"], orig, r["method"]]
            assert (r["n"], r["k"], r["called"], r["rejected"], r["tp"], r["fp"]) == (
                v.n_provided,
                v.n_qc,
                v.n_method_accepted,
                v.method_rejected,
                v.tp,
                v.fp,
            )
            assert (r["positive"], r["negative"], r["unknown"]) == (
                v.reference_positive,
                v.reference_negative,
                v.reference_unknown,
            )
            assert np.isclose(
                r["src_gap_pp"], v.minimum_composition_error_pp, atol=1e-8, rtol=0, equal_nan=True
            )
        out += 1
    assert out == 15
    return out


def process(folder, pairs, flow, met, hat):
    sid = folder.name
    ds, sm = sid.split("__", 1)
    prot = ds != "hatje"
    g = np.array(track(folder / "genes.tsv").read_text(encoding="utf8").splitlines())
    x = sparse.load_npz(track(folder / "counts.npz")).tocsc()
    assert x.has_canonical_format and (x.data > 0).all() and np.issubdtype(x.dtype, np.integer)
    cell = read(
        folder / "cells.tsv.gz",
        usecols=[
            "barcode",
            "sample",
            "donor",
            "cd45_domain",
            "umi",
            "detected_genes",
            "mt_pct",
            "frozen_QC",
            "alternative_QC",
        ],
    )
    n = len(cell)
    bar = cell.barcode.to_numpy()
    assert (
        x.shape == (len(g), n)
        and cell.barcode.is_unique
        and cell["sample"].eq(sm).all()
        and cell.donor.nunique() == 1
    )
    u = np.asarray(x.sum(axis=0)).ravel().astype(np.int64)
    ng = np.diff(x.indptr)
    ig = np.char.startswith(g, "MT-")
    ir = np.isin(g, ["MT-RNR1", "MT-RNR2"])
    ic = np.isin(g, COMMON)
    assert ic.sum() == 12
    mt = sumat(x, ig)
    rr = sumat(x, ir)
    cm = sumat(x, ic)
    del x
    assert np.array_equal(u, cell.umi) and np.array_equal(ng, cell.detected_genes)
    assert np.allclose(100 * mt / np.maximum(1, u), cell.mt_pct, atol=1e-8, rtol=0)
    mm, mads = masks(u, ng, mt, rr, cm)
    for k in ("primary", "alt"):
        assert np.array_equal(mm[k], cell[ANCHOR[k]])
    use = ["barcode", "donor", "M4_anchor_identity"] + [
        j + t for j in CT for t in ["_label", "_identity"]
    ]
    if not prot:
        use += ["celltype2", "technology", "tissue"]
    if ds == "kwok":
        use += ["batch"]
    d = aligned(read(P / "rna" / (sid + ".tsv.gz"), usecols=use), bar)
    s = aligned(read(P / "R_results" / sid / "SingleR.tsv.gz"), bar)
    nat = aligned(read(W / "native" / (sid + ".tsv.gz")), bar)
    assert (
        np.array_equal(nat.mt_total, mt)
        and np.array_equal(nat.rrna, rr)
        and np.array_equal(nat.common, cm)
    )
    for key in mm:
        assert np.array_equal(vec(nat[key]) != -2, mm[key]), (sid, key)
    dn = cell.donor.iloc[0]
    assert d.donor.eq(dn).all()
    start = dict(cohort=ds, sample=sm, donor=dn, stratum="all", batch="", tissue="", tech="")
    if ds == "kwok":
        assert d.batch.nunique() == 1
        start.update(stratum=pairs.get(sm, ("other", None))[0], batch=d.batch.iloc[0])
        if sm in pairs:
            assert dn == pairs[sm][1]
    scope = np.ones(n, bool) if prot else vec(cell.cd45_domain).astype(bool)
    if prot:
        ref = aligned(
            read(P / "references" / (sid + ".tsv.gz"), usecols=["barcode", "protein_reference"]),
            bar,
        )
        groups = {z: vec(ref.protein_reference == z) for z in GROUPS}
    else:
        tissue = d.tissue.iloc[0]
        tech = d.technology.iloc[0]
        start.update(tissue=tissue, tech=tech, flow_pct=float(flow.loc[dn, tissue].percent))
        groups = {
            "author_neut": vec(d.celltype2 == "neutrophil")[scope],
            "author_other": vec(d.celltype2 != "neutrophil")[scope],
        }
    assert sum(map(qty, groups.values())) == qty(scope)
    ff = {
        "M4_anchor": vec(d.M4_anchor_identity).astype(bool),
        RAW: vec(s.SingleR_label == "Neutrophils"),
        F: vec(s.SingleR_pruned_provided_cell_set == "Neutrophils"),
    }
    rrj = {
        "M4_anchor": np.zeros(n, bool),
        RAW: vec(s.SingleR_label.isin(["unknown", "zero_counts", "QC_fail"])),
        F: vec(s.SingleR_pruned_provided_cell_set.isin(["unknown", "zero_counts", "QC_fail"])),
    }
    for j in CT:
        ff[j] = vec(d[j + "_identity"]).astype(bool)
        rrj[j] = vec(d[j + "_label"].isin(["unknown", "zero_counts"]))
    ff = {m: y[scope] for m, y in ff.items()}
    rrj = {m: y[scope] for m, y in rrj.items()}
    meta = dict(
        src=start,
        n=qty(scope),
        groups=groups,
        counts={k: qty(v) for k, v in groups.items()},
        protein=prot,
    )
    nc = qty(scope)
    seps = []
    comps = []
    long = []
    dist = []
    for label, ix in groups.items():
        ii = np.flatnonzero(scope)[ix]
        row = dict(**start, group=label, source_n=len(ii))
        for measure, value in [
            ("umi", u),
            ("other_rna", u - mt),
            ("mito", mt),
            ("mt_rrna", rr),
            ("mt_common", cm),
            ("mt_pct", 100 * mt / np.maximum(1, u)),
            ("rrna_pct", 100 * rr / np.maximum(1, u)),
            ("genes", ng),
        ]:
            qs = np.quantile(value[ii], [0.25, 0.5, 0.75]) if len(ii) else [np.nan] * 3
            for key, qt in zip(("p25", "median", "p75"), qs):
                row[f"{measure}_{key}"] = qt
        row["n_mt_ge10"] = qty(10 * mt[ii] >= u[ii])
        row["n_rr_exclusion_rescued"] = qty(mm["alt_no_rr"][ii] & ~mm["alt"][ii])
        dist.append(row)
    fixed = ff[F]
    h0 = qty(fixed)
    p = h0 / nc
    for key, mask in mm.items():
        keep = mask[scope]
        k = qty(keep)
        status = vec(nat[key])[scope]
        frozen_est = pct(qty(keep & fixed), k)
        native_est = pct(qty(status == 1), k)
        seps.extend(
            one_scope(meta, keep, {**ff, A: status == 1}, {**rrj, A: status == -1}, key, {})
        )
        comp = dict(
            **start,
            mask=key,
            n=nc,
            k=k,
            source_pct=100 * p,
            fixed_pct=frozen_est,
            native_pct=native_est,
            selection_pp=frozen_est - 100 * p,
            repruning_pp=native_est - frozen_est,
            total_pp=native_est - 100 * p,
        )
        for group, ix in groups.items():
            rem = ix & ~keep
            comp[group + "_pp"] = pct(p * qty(rem) - qty(fixed & rem), k)
        if k:
            assert abs(sum(comp[j + "_pp"] for j in groups) - comp["selection_pp"]) < 1e-8
        comps.append(comp)
    checked = verify_anchors(seps, met, hat)
    for key, mask, extra in grid(u, ng, mt):
        long.extend(one_scope(meta, mask[scope], ff, rrj, key, extra))
    audit = dict(
        **start,
        input_n=n,
        analysis_n=nc,
        anchors_checked=checked,
        mt_features=qty(ig),
        rrna_features=qty(ir),
        mad_umi=mads[0],
        mad_genes=mads[1],
        mad_mt=mads[2],
        zero_mad_skipped=sum(v == 0 for v in mads),
    )
    return seps, comps, long, dist, audit


def verify_protocol():
    expected = json.loads((W / "lock.json").read_text(encoding="utf8"))["protocol"]
    if digest(W / "PROTOCOL.md") != expected:
        raise ValueError("Filter protocol checksum mismatch")


def build(dest, wait=0):
    start = datetime.datetime.now().astimezone().isoformat()
    verify_protocol()
    if (dest / "run.json").exists():
        raise FileExistsError("Choose another output folder to retain this run")
    dest.mkdir(exist_ok=True)
    for path in [
        REF,
        W / "lock.json",
        W / "PROTOCOL.md",
        W / "native.R",
        W / "run_native.py",
        W / "analyse.py",
    ]:
        track(path)
    pairs = read(STUDY_DIR / "kwok_acute_recovery_pairs.tsv")
    info = {k: ("paired_acute", x.patient_id) for x in pairs.itertuples() for k in [x.acute_id]}
    info.update({x.recovery_id: ("recovery", x.patient_id) for x in pairs.itertuples()})
    assert len(info) == 18 and len(pairs) == 9
    flow = read(STUDY_DIR / "hatje_flow_reference_medians.tsv").set_index(
        ["donor", "tissue"], verify_integrity=True
    )
    met = read(T / "protein_method_metrics_by_sample.tsv").set_index(
        ["dataset", "sample", "domain", "method"], verify_integrity=True
    )
    hat = (
        read(T / "hatje_sample_errors.tsv")
        .query("denominator=='nonplatelet'")
        .set_index(["sample", "domain", "method"], verify_integrity=True)
    )
    folders = [
        p for ds in ["kwok", "plaque", "hatje"] for p in sorted((P / "inputs").glob(ds + "__*"))
    ]
    assert len(folders) == 75
    records = []
    decomp = []
    grids = []
    groups = []
    inventory = []
    limit = time.monotonic() + wait
    for j, p in enumerate(folders, 1):
        while not (W / "native" / (p.name + ".tsv.gz")).exists() and time.monotonic() < limit:
            time.sleep(2)
        for file in ["counts.mtx.gz", "r_metadata.tsv"]:
            track(p / file)
        ss, dd, gg, dist, check = process(p, info, flow, met, hat)
        records.extend(ss)
        decomp.extend(dd)
        grids.append(pd.DataFrame(gg))
        groups.extend(dist)
        inventory.append(check)
        print(j, p.name, check["input_n"], "verified", flush=True)
    inv = pd.DataFrame(inventory)
    assert inv.groupby("cohort").input_n.sum().to_dict() == {
        "kwok": 272993,
        "plaque": 26226,
        "hatje": 322323,
    }
    assert inv[inv.cohort == "kwok"].donor.nunique() == 39
    assert len(records) == 75 * 12 * 6 and len(decomp) == 75 * 12
    grid_all = pd.concat(grids, ignore_index=True)
    assert len(grid_all) == 75 * 216 * 5
    frames = {
        "anchors.tsv": pd.DataFrame(records),
        "decomposition.tsv": pd.DataFrame(decomp),
        "grid.tsv.gz": grid_all,
        "feature_summary.tsv": pd.DataFrame(groups),
        "audit_samples.tsv": inv,
    }
    for f, df in frames.items():
        compression = (
            {"method": "gzip", "compresslevel": 4, "mtime": 0} if f.endswith(".gz") else None
        )
        df.to_csv(dest / f, sep="\t", index=False, compression=compression, float_format="%.12g")
    verify_protocol()
    doc = dict(
        start=start,
        completed=datetime.datetime.now().astimezone().isoformat(),
        py=sys.version,
        numpy=np.__version__,
        scipy=scipy.__version__,
        pandas=pd.__version__,
        OS=platform.platform(),
        inputs=checks,
        output_sha256={key: digest(dest / key) for key in frames},
        rows={k: len(v) for k, v in frames.items()},
        n_input=int(inv.input_n.sum()),
        n_anchor_checks=int(inv.anchors_checked.sum()),
    )
    (dest / "run.json").write_text(json.dumps(doc, ensure_ascii=False, indent=2), encoding="utf8")
    print("PASS", doc["rows"])


if __name__ == "__main__":
    args = argparse.ArgumentParser()
    args.add_argument("--out", default="results")
    args.add_argument("--wait", type=int, default=0)
    opts = args.parse_args()
    build(W / opts.out, opts.wait)
