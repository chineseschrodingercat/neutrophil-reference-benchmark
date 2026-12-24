import json

import numpy as np
import pandas as pd
from common import STUDY_DIR, H, O, W, X, data_dirs, rd, write

assert (
    H(W / "LIU_AMENDMENT.md")
    == json.loads((W / "audit/liu_secondary_lock.json").read_text())["hash"]
)
dsb = rd(X / "liu/dsb.tsv.gz").set_index("barcode")
assert dsb.index.is_unique
ss = rd(W / "audit/liu_samples.tsv")
pb = pd.read_excel(STUDY_DIR / "covid19/mmc6.xlsx", sheet_name="PBMC Samples", header=1)
t = ss[ss.Class == "COVID"].merge(
    pb[["subject_id", "visit", "days_from_symptom_onset_to_sample_drawn"]].rename(
        columns={"days_from_symptom_onset_to_sample_drawn": "s6_days"}
    ),
    on=["subject_id", "visit"],
    validate="one_to_one",
)
assert len(t) == len(pb) == 54 and np.allclose(t.tso_min, t.s6_days, equal_nan=True)
t["earliest"] = t.groupby("Subject").s6_days.transform("min")
t["late_30"] = t.earliest >= 30
write(t, W / "audit/liu_S6_match.tsv")
hc = pd.read_excel(STUDY_DIR / "covid19/mmc6.xlsx", sheet_name="Healthy Volunteers", header=1)
assert set(hc.subject_id) == set(
    ss[ss.Class == "HC"].Subject.replace(
        {"HDVO_PBMC": "HDVO", "HDML_PBMC": "HDML", "CHI014": "CHI-014"}
    )
)
print(t.Subject.nunique(), t[t.late_30].Subject.nunique(), t[t.earliest.isna()].Subject.unique())


def gate(pos, neg):
    assert not (pos & neg).any()
    return np.where(pos, "positive", np.where(neg, "negative", "unknown"))


qc = []
diag = []
over = []
gate_counts = []
details = []
for p in data_dirs(["Liu"]):
    m = rd(p / "meta.tsv.gz")
    a = rd(p / "adt.tsv.gz").set_index("id")
    b = dsb.loc[m.barcode].reset_index(drop=True)
    s = rd(p / "reference.tsv.gz")
    hist = rd(W / "audit" / (p.name + "_context.tsv.gz"))
    assert (
        np.array_equal(m.id, s.id)
        and np.array_equal(a.index, m.id)
        and np.array_equal(m.barcode, hist.barcode)
    )
    z = pd.DataFrame({"id": m.id})
    iso = a[["IgG1Kiso", "IgG2aKiso", "IgG2bKiso", "ratIgG2bKiso"]].max(axis=1)
    hit = a.ge((iso + 1) * 3, axis=0) & a.ge(10)
    tb = ((hit.CD3 & hit.CD5) | (hit.CD19 & hit.CD20)).to_numpy()
    controls = ((b.CD3 >= 3.5) & (b.CD5 >= 3.5)) | ((b.CD19 >= 3.5) & (b.CD20 >= 3.5))
    comp = ["CD3", "CD19", "CD56", "CD14", "HLA-DR", "CD193"]
    for cutoff, tag in [(3.5, "dsb35"), (3, "dsb3"), (5, "dsb5")]:
        hi = b >= cutoff
        lo = b <= 1
        pos = hi.CD66b & (hi.CD15 | hi.CD16) & lo[comp].all(axis=1)
        neg = (
            lo.CD66b & lo.CD15 & (hi.CD3 | hi.CD19 | hi.CD56 | (hi.CD14 & hi["HLA-DR"]) | hi.CD193)
        )
        z[tag] = gate(pos, neg)
    z["dualTB"] = np.where(controls, "negative", "unknown")
    z["heldout"] = "unknown"
    for subj, g in m.groupby("subject"):
        tr = controls & (m.subject != subj)
        nc = int(tr.sum())
        rec = {
            "cohort": p.name,
            "held_subject": subj,
            "n_calibrators": nc,
            "n_calibration_subjects": m.subject[tr].nunique(),
        }
        if nc >= 100:
            c66 = max(3.5, b.loc[tr, "CD66b"].quantile(0.99))
            c15 = max(3.5, b.loc[tr, "CD15"].quantile(0.99))
            pos = (
                (b.CD66b > c66)
                & (b.CD15 > c15)
                & ((b.CD16 >= 3.5) | (b.CD10 >= 3.5))
                & (b[comp] <= 1).all(axis=1)
            )
            neg = controls & (b.CD66b <= c66) & (b.CD15 <= c15)
            z.loc[g.index, "heldout"] = gate(pos[g.index], neg[g.index])
            rec.update(c66=c66, c15=c15)
        qc.append(rec)
    write(z, p / "reference_secondary.tsv.gz")
    for lbl, group in [
        ("all", np.ones(len(m), bool)),
        ("raw_TB", tb),
        ("dsb_TB", controls),
        ("author_Granulocytes", hist.adjustedcelltype == "Granulocytes"),
        ("author_Dblt_TGran", hist.adjustedcelltype == "Dblt_T:Granulocytes"),
    ]:
        r = dict(batch=p.name, group=lbl, n=int(group.sum()))
        for marker in ("CD66b", "CD15", "CD16"):
            r[marker + "_raw_high"] = int(hit[marker].to_numpy()[group].sum())
            r[marker + "_dsb_high"] = int((b[marker][group] >= 3.5).sum())
        r["raw_both_high"] = int((hit.CD66b.to_numpy()[group] & hit.CD15.to_numpy()[group]).sum())
        r["dsb_both_high"] = int(((b.CD66b[group] >= 3.5) & (b.CD15[group] >= 3.5)).sum())
        diag.append(r)
    for lab in ["primary", "strict", "iso2", "iso4", "dsb35", "dsb3", "dsb5", "dualTB", "heldout"]:
        cl = s[lab] if lab in s else z[lab]
        ii = cl == "positive"
        jj = cl == "negative"
        row = dict(
            batch=p.name,
            gate=lab,
            positive=int(ii.sum()),
            negative=int(jj.sum()),
            unknown=int((~ii & ~jj).sum()),
            pos_units=m.subject[ii].nunique(),
            neg_units=m.subject[jj].nunique(),
            pos_mixed=int((ii & m.author_mixed).sum()),
            pos_author_NK=int((ii & hist.adjustedcelltype.str.startswith("NK", na=False)).sum()),
            pos_author_gran=int((ii & (hist.adjustedcelltype == "Granulocytes")).sum()),
        )
        gate_counts.append(row)
        for (sample, subject), zz in m.groupby(["sample", "subject"]):
            details.append(
                dict(
                    batch=p.name,
                    sample=sample,
                    subject=subject,
                    gate=lab,
                    n=len(zz),
                    positive=int(ii[zz.index].sum()),
                    negative=int(jj[zz.index].sum()),
                )
            )
        for (adm, kind), n in (
            pd.DataFrame(dict(author=hist.adjustedcelltype, reference=cl))
            .groupby(["author", "reference"], dropna=False)
            .size()
            .items()
        ):
            over.append(dict(batch=p.name, gate=lab, author=adm, reference=kind, n=n))
for name, rows in [
    ("liu_dsb_background", qc),
    ("liu_dual_lineage_diagnostic", diag),
    ("liu_author_context", over),
    ("liu_gate_counts", gate_counts),
    ("liu_by_sample_gates", details),
]:
    write(pd.DataFrame(rows), O / (name + ".tsv"))
print(
    pd.DataFrame(gate_counts)
    .query('gate in ["primary","dsb35","heldout","dualTB"]')
    .to_string(index=False)
)
