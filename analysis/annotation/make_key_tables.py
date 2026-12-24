"""Auditable tables for the requested comparisons, descriptive paired uncertainty only."""

import numpy as np
import pandas as pd
from common import O, rd, seed, write
from summaries import stats

rng = np.random.default_rng(seed)
d = rd(O / "Kwok_patient_pairs.tsv")
rows = []
for m, x in d.groupby("method"):
    a = x[x.domain == "primary"].set_index("pair")
    b = x[x.domain == "alt"].set_index("pair").loc[a.index]
    for group, ix in [
        ("all", a.index),
        ("same_batch", a.index[a.same_batch]),
        ("cross_batch", a.index[~a.same_batch]),
    ]:
        y, z = a.loc[ix], b.loc[ix]
        row = dict(
            method=m,
            group=group,
            n=len(ix),
            primary_down=int(y.decrease.sum()),
            alternative_down=int(z.decrease.sum()),
            primary_above=int(y.recovery_above.sum()),
            alternative_above=int(z.recovery_above.sum()),
        )
        for key, v in [
            ("primary", y.change),
            ("alternative", z.change),
            ("shift", z.change - y.change),
        ]:
            n, mean, lo, hi = stats(v, rng)
            assert n == len(ix)
            row.update({key + "_pp": mean, key + "_low": lo, key + "_high": hi})
        rows.append(row)
write(pd.DataFrame(rows), O / "paired_effects.tsv")
wide = []
for ds, gate in [
    ("KaiserRecon", "pooled99"),
    ("Liu", "dualTB"),
    ("Kwok", "primary"),
    ("Plaque", "primary"),
    ("Abc", "primary"),
]:
    a = rd(O / (ds + "_pooled.tsv"))
    s = a[(a.gate == gate) & (a.domain == "primary") & (a.subset == "all")].set_index("method")
    for val in ("tp", "P", "fp", "Nk", "reject", "reject_neg", "recovery", "fpr", "h", "k"):
        wide.append(s[val].rename(ds + "_" + val))
pd.concat(wide, axis=1).to_csv(
    O / "primary_comparison_wide.csv", encoding="utf-8-sig", float_format="%.8g"
)
u = rd(O / "KaiserRecon_pooled_adt.tsv")
v = []
for gate, q in u.groupby("gate"):
    for lib, qq in [("all", q), *q.groupby("library")]:
        r = qq[(qq.pos > 0) & (qq.neg > 0)]
        v.append(
            dict(
                gate=gate,
                scope=lib,
                n_positive_aliases=sum(qq.pos > 0),
                n_negative_aliases=sum(qq.neg > 0),
                support_both=len(r),
                positive_CD10_clr_larger=sum(
                    r.positive_CD10_clr_median > r.negative_CD10_clr_median
                ),
                positive_CD10_fold_larger=sum(
                    r.positive_CD10_fold_median > r.negative_CD10_fold_median
                ),
                n_pos=qq.pos.sum(),
                n_neg=qq.neg.sum(),
            )
        )
write(pd.DataFrame(v), O / "KaiserRecon_CD10_check.tsv")
# Per-library/donor cross-method marker comparison on the common support set
r = rd(O / "KaiserRecon_antigen.tsv")
s = r[
    (r.domain == "primary") & r.method.isin(["SingleR", "SCN", "Seurat", "ScType", "scANVI"])
].copy()
idx = s.groupby("subject").both20.all()
m = (
    s[s.subject.isin(idx[idx].index)]
    .groupby("method")[["clr_combo", "clr15", "clr16", "clr3"]]
    .agg(["size", "mean"])
)
m.columns = ["_".join(t) for t in m.columns]
write(m.reset_index(), O / "KaiserRecon_common_support.tsv")
q = rd(O / "Liu_by_batch.tsv")
write(
    q[(q.domain == "primary") & (q.gate == "dualTB")][
        ["method", "batch", "units", "N", "Nk", "h", "fp", "reject_neg", "fpr"]
    ],
    O / "liu_eligible_negatives.tsv",
)
print("PASS", len(rows), len(v), int(idx.sum()))
