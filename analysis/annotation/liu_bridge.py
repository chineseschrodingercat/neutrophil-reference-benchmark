"""Post hoc negative-control diagnostic for the repeated healthy alias, not additional subjects."""

import pandas as pd
from common import O, W, X, data_dirs, rd, write

dsb = rd(X / "liu/dsb.tsv.gz").set_index("barcode")
rows = []
for p in data_dirs(["Liu"]):
    m = rd(p / "meta.tsv.gz")
    r = rd(p / "reference.tsv.gz")
    a = rd(p / "reference_secondary.tsv.gz")
    z = rd(W / "audit" / (p.name + "_context.tsv.gz"))
    q = dsb.loc[m.barcode].reset_index(drop=True)
    assert r.id.equals(m.id) and a.id.equals(m.id) and z.barcode.equals(m.barcode)
    for key, ii in [
        ("CHI014", m.subject.eq("CHI014")),
        ("others", m.subject.ne("CHI014")),
        ("all", m.subject.notna()),
    ] + [(sm, m["sample"] == sm) for sm in m.loc[m.subject.eq("CHI014"), "sample"].unique()]:
        tb = ii & (a.dualTB == "negative")
        raw = tb & r.cd66b_high & r.cd15_high
        den = tb & (q.CD66b >= 3.5) & (q.CD15 >= 3.5)
        rows.append(
            dict(
                batch=p.name,
                stratum=key,
                records=m[ii]["sample"].nunique(),
                subjects=m[ii].subject.nunique(),
                cells=ii.sum(),
                dual_tb=tb.sum(),
                raw_dual_gran_in_tb=raw.sum(),
                raw_pct=100 * raw.sum() / tb.sum() if tb.sum() else None,
                dsb_dual_gran_in_tb=den.sum(),
                dsb_pct=100 * den.sum() / tb.sum() if tb.sum() else None,
                primary_protein_pos=sum(ii & (r.primary == "positive")),
                primary_protein_neg=sum(ii & (r.primary == "negative")),
                author_gran=sum(ii & (z.adjustedcelltype == "Granulocytes")),
                author_mixed_TG=sum(ii & (z.adjustedcelltype == "Dblt_T:Granulocytes")),
            )
        )
d = pd.DataFrame(rows)
write(d, O / "liu_repeated_control.tsv")
print(
    d[d.stratum.isin(["CHI014", "others", "all"])][
        [
            "batch",
            "stratum",
            "dual_tb",
            "raw_dual_gran_in_tb",
            "raw_pct",
            "dsb_dual_gran_in_tb",
            "dsb_pct",
        ]
    ]
    .round(3)
    .to_string(index=False)
)
