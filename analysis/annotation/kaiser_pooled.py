"""Secondary background diagnostics. No reading of RNA calls or protein prediction results."""

import json
import sys

import h5py
import numpy as np
import pandas as pd
from common import H, O, W, X, data_dirs, jwrite, rd, write
from scipy import sparse

assert (
    H(W / "KAISER_AMENDMENT.md")
    == json.loads((W / "audit/kaiser_secondary_lock.json").read_text())["hash"]
)


def ambient(k):
    dest = X / f"kaiser{k}/ambient_pooled.json"
    if dest.exists():
        return json.loads(dest.read_text())
    with h5py.File(W.parent / f"external/Kaiser_10402868/sepsis{k}_raw_feature_bc_matrix.h5") as h:
        a = h["matrix"]
        g = a["features/name"].asstr()[:]
        ft = a["features/feature_type"].asstr()[:]
        x = sparse.csc_matrix(
            (a["data"][:].astype(np.int64), a["indices"][:], a["indptr"][:]), shape=a["shape"][:]
        )
        hto = (ft == "Antibody Capture") & np.char.startswith(g.astype(str), "HAB")
        others = (ft == "Antibody Capture") & ~hto & (g != "CD41")
        cand = x[hto].sum(0).A1 == 0
        nonzero = x[others].sum(0).A1
        failed = int((cand & (nonzero >= 5)).sum())
        support = int((cand & (nonzero > 0)).sum())
        n = int(cand.sum())
        raw = x[others][:, cand].sum(axis=1).A1
        assert support >= 1000 and failed < 1000
        d = dict(
            n=n,
            support=support,
            failed_n=failed,
            totals={str(i): int(j) for i, j in zip(g[others], raw)},
        )
        jwrite(dest, d)
        return d


def main(pref):
    count = []
    diag = []
    for p in data_dirs([pref]):
        print(p.name, flush=True)
        a = rd(p / "adt.tsv.gz").set_index("id")
        s = rd(p / "meta.tsv.gz", usecols=["id", "sample", "batch", "subject"]).set_index("id")
        assert a.index.equals(s.index)
        z = np.log1p(a.div(np.exp(np.log1p(a).mean(axis=1)), axis="index"))
        r = pd.DataFrame(
            {
                "clr15": z.CD15,
                "clr16": z.CD16,
                "clr3": z.CD3,
                "clr10": z.CD10,
                "clr_combo": (z.CD15 + z.CD16) / 2,
            }
        )
        am = ambient(int(p.name[-1]))
        bg = pd.Series(am["totals"]).astype(float) + 1
        bg /= bg.sum()
        rel = (a[bg.index] + 1).div(bg, axis="columns")
        scale = rel[["SIGLEC10", "CD14", "CD19", "CD56"]].median(axis=1)
        ratio = rel.div(scale, axis="index")
        for m in ["CD15", "CD16", "CD10", "CD3", "CD4"]:
            r["fold_" + m] = ratio[m]
        for par in ["pooled99", "pooled95", "pooled995"]:
            r[par] = "unknown"
        for subj, part in s.groupby("subject"):
            use = s.subject != subj
            ix = part.index
            c3 = max(2, ratio.CD3[use].quantile(0.90))
            c4 = max(2, ratio.CD4[use].quantile(0.90))
            tc = (ratio.CD3 >= c3) & (ratio.CD4 >= c4)
            train = tc & use
            assert set(s.loc[train, "subject"]).isdisjoint({subj})
            for tag, v in [("pooled99", 0.99), ("pooled95", 0.95), ("pooled995", 0.995)]:
                row = dict(
                    library=p.name,
                    alias=subj,
                    gate=tag,
                    background_n=am["n"],
                    fold3=c3,
                    fold4=c4,
                    n_train=int(train.sum()),
                    other_aliases=s.subject[train].nunique(),
                    eligible=False,
                )
                if row["n_train"] >= 100 and row["other_aliases"] >= 2:
                    c15 = max(2, ratio.CD15[train].quantile(v))
                    c16 = max(2, ratio.CD16[train].quantile(v))
                    pos = (
                        (ratio.CD15 > c15)
                        & (ratio.CD16 > c16)
                        & (a.CD15 >= 10)
                        & (a.CD16 >= 10)
                        & (ratio.CD3 < c3)
                        & (ratio.CD4 < c4)
                        & (ratio[["CD19", "CD14", "CD56"]] < 2).all(axis=1)
                    )
                    neg = tc & (ratio.CD15 <= c15) & (ratio.CD16 <= c16)
                    assert not (pos & neg).any()
                    r.loc[ix, tag] = np.where(
                        pos.loc[ix], "positive", np.where(neg.loc[ix], "negative", "unknown")
                    )
                    row.update(eligible=True, fold15=c15, fold16=c16)
                row.update(
                    n=len(ix),
                    pos=int((r.loc[ix, tag] == "positive").sum()),
                    neg=int((r.loc[ix, tag] == "negative").sum()),
                )
                for label in ("positive", "negative", "unknown"):
                    vec = r.loc[ix]
                    val = vec[vec[tag] == label]
                    row[label + "_CD10_clr_median"] = val.clr10.median() if len(val) else None
                    row[label + "_CD10_fold_median"] = val.fold_CD10.median() if len(val) else None
                count.append(row)
        print("background", am["n"], "classes", r.pooled99.value_counts().to_dict(), flush=True)
        write(r.rename_axis("id").reset_index(), p / "reference_secondary.tsv.gz")
    write(pd.DataFrame(count), O / (pref + "_pooled_adt.tsv"))


if __name__ == "__main__":
    main(sys.argv[1])
