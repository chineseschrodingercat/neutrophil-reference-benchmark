"""Apply the original masks and bound functions to the two external cohorts with fixed calls."""

import gzip
import sys

import numpy as np
import pandas as pd
from common import H, O, W, data_dirs, genes, jwrite, rd, rowindex, write
from evaluate import checked, predictions, refs
from scipy import sparse
from summaries import combine

sys.path.insert(0, str(W.parent / "quality"))
from analyse import COMMON, GROUPS, grid, masks, one_scope, sumat

M = [
    "SingleR_fixed",
    "SingleR_raw",
    "Seurat",
    "scANVI",
    "ScType",
    "SCN",
    "CTLow",
    "CTHigh",
    "M4",
    "CTref",
]
gates = {"KaiserRecon": ["primary", "pooled99"], "Liu": ["primary", "dualTB"]}


def summarize(a):
    key = ["dataset", "gate", "mask"]
    z = a[a.method == "Seurat"]
    assert len(z) * len(M) == len(a) and not z.duplicated(key + ["sample"]).any()
    cols = ["n", "k"] + [k + s for k in GROUPS for s in ("", "_kept")]
    rates = ["retained_pct"] + [k + "_ret_pct" for k in GROUPS]
    o = z.groupby(key)[cols].sum()
    for n, d in [("k", "n")] + [(g + "_kept", g) for g in GROUPS]:
        o["retained_pct" if n == "k" else d + "_ret_pct"] = 100 * o[n] / o[d].replace(0, np.nan)
    o["samples"] = z.groupby(key).size()
    o["nonempty"] = (z[z.k > 0].groupby(key).size()).reindex(o.index, fill_value=0)
    su = z.groupby(key + ["subject"])[rates].mean()
    o = o.join(su.groupby(level=key).mean().add_prefix("unit_mean_"))
    o = o.join(su.groupby(level=key).count().add_prefix("units_for_"))
    t = a[
        key + ["method", "subject", "k", "called", "pct", "src_side", "kept_side", "rejected"]
    ].copy()
    s = t.src_side.isin(["above", "below"])
    v = t.kept_side.isin(["above", "below"])
    t["source_only"] = s & ~v
    t["retained_only"] = ~s & v
    t["both"] = s & v
    t["empty"] = t.k == 0
    t["inside_both"] = ~(s | v | t["empty"])
    k = key + ["method"]
    q = t.groupby(k)[
        ["called", "k", "rejected", "source_only", "retained_only", "both", "inside_both", "empty"]
    ].sum()
    q["unit_mean_call_pct"] = t.groupby(k + ["subject"]).pct.mean().groupby(level=k).mean()
    q["pooled_call_pct"] = 100 * q.called / q.k.replace(0, np.nan)
    return o.reset_index(), q.reset_index()


def verify(sample, dataset):
    a = sample[sample["mask"].isin(["source", "primary", "alt"])].copy()
    a["domain"] = a["mask"]
    t = combine(dataset)
    t = t[
        t.domain.isin(["source", "primary", "alt"]) & t.gate.isin(gates[dataset]) & t.method.isin(M)
    ]
    u = a.merge(
        t, on=["sample", "gate", "domain", "method"], validate="one_to_one", suffixes=("", "_old")
    )
    assert len(u) == len(t) == len(a)
    for x, y in [
        ("k", "k_old"),
        ("n", "n_old"),
        ("positive", "P"),
        ("negative", "N"),
        ("positive_kept", "Pk"),
        ("negative_kept", "Nk"),
        ("called", "h"),
        ("rejected", "reject"),
        ("tp", "tp_old"),
        ("fp", "fp_old"),
        ("kept_side", "kept_side_old"),
        ("src_side", "src_side_old"),
    ]:
        assert (u[x] == u[y]).all(), (x, y)
    return len(u)


def generate(ds):
    records = []
    grids = []
    logs = []
    for p in data_dirs([ds]):
        m = rd(p / "meta.tsv.gz")
        assert m.analysis.all()
        names = genes(p)
        x = sparse.load_npz(p / "rna.npz")
        assert set(COMMON) <= set(names)
        cm = sumat(x, rowindex(names, COMMON))
        rr = sumat(x, np.flatnonzero(np.isin(names, ["MT-RNR1", "MT-RNR2"])))
        assert np.array_equal(
            m.mt_counts, sumat(x, np.flatnonzero(np.char.startswith(names, "MT-")))
        )
        del x
        lab, _, _ = refs(p, m, True)
        y, r = predictions(p, m, True)
        c = checked(p, "CTref", m.id)
        y["CTref"] = c.call.to_numpy()
        r["CTref"] = c.rejected.to_numpy()
        for sm, b in m.groupby("sample"):
            ix = b.index.to_numpy()
            n = len(ix)
            u, ng, mt = [b[col].to_numpy(dtype=np.int64) for col in ["umi", "n_genes", "mt_counts"]]
            mm, mad = masks(u, ng, mt, rr[ix], cm[ix])
            assert np.array_equal(mm["primary"], b.primary) and np.array_equal(mm["alt"], b.alt)
            assert len(mm) == 12
            stem = dict(dataset=ds, batch=p.name, sample=sm, subject=b.subject.iloc[0])
            logs.append(
                dict(
                    **stem,
                    n=n,
                    mt_features=",".join(names[np.char.startswith(names, "MT-")]),
                    mt_total=mt.sum(),
                    rrna=rr[ix].sum(),
                    common=cm[ix].sum(),
                    mad_umi=mad[0],
                    mad_gene=mad[1],
                    mad_mt=mad[2],
                )
            )
            calls = {s: y[s][ix] for s in M}
            reject = {s: r[s][ix] for s in M}
            gg = list(grid(u, ng, mt))
            assert len(gg) == 216 and len(set(z[0] for z in gg)) == 216
            for gate in gates[ds]:
                group = {s: lab[gate][ix] == s for s in GROUPS}
                cnt = {s: int(v.sum()) for s, v in group.items()}
                assert sum(cnt.values()) == n
                meta = dict(
                    src=dict(**stem, gate=gate), n=n, protein=True, groups=group, counts=cnt
                )
                for key, keep in mm.items():
                    records.extend(one_scope(meta, keep, calls, reject, key, {}))
                for key, keep, pars in gg:
                    grids.extend(one_scope(meta, keep, calls, reject, key, pars))
        print(p.name, len(grids), flush=True)
    return pd.DataFrame(records), pd.DataFrame(grids), pd.DataFrame(logs)


def main():
    rec = []
    aud = []
    qc = []
    out = []
    ncheck = 0
    nrows = 0
    dest = O / "external_qc_grid.tsv.gz"
    with gzip.GzipFile(
        filename=str(dest.with_suffix(".tmp")), mode="wb", compresslevel=3, mtime=0
    ) as ff:
        for ds in gates:
            rows, gr, log = generate(ds)
            ncheck += verify(rows, ds)
            for part, dt in [("grid", gr), ("named", rows)]:
                v, z = summarize(dt)
                qc.append(v.assign(family=part))
                out.append(z.assign(family=part))
            assert len(gr) == len(log) * 216 * 2 * len(M)
            gr.to_csv(ff, sep="\t", index=False, header=not nrows, float_format="%.10g")
            nrows += len(gr)
            rec.append(rows)
            aud.append(log)
            del gr
    assert nrows == 93 * 216 * 2 * len(M) and ncheck == 93 * 3 * 2 * len(M)
    dest.with_suffix(".tmp").replace(dest)
    for group, name in [
        (rec, "named.tsv.gz"),
        (aud, "features.tsv"),
        (qc, "retention.tsv"),
        (out, "bound_summary.tsv"),
    ]:
        write(pd.concat(group, ignore_index=True), O / ("external_qc_" + name))
    jwrite(
        W / "audit/external_qc.json",
        dict(
            anchors_checked=ncheck,
            grid_rows=nrows,
            named_rows=sum(map(len, rec)),
            methods=M,
            extension=H(W / "FILTERS.md"),
            implementation=H(W.parent / "quality/analyse.py"),
        ),
    )
    print("PASS", nrows, ncheck)


if __name__ == "__main__":
    main()
