import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd

P = Path(__file__).resolve().parent
S = P.parent / "studies"
O = P / "tables"
O.mkdir(exist_ok=True)
DOMAINS = ["provided_cell_set", "frozen_QC", "alternative_QC"]
METHODS = ["M4_anchor", "CellTypist_Low", "CellTypist_High", "SingleR_pruned", "SingleR_raw"]


def frac(a, b):
    return float(a) / float(b) if b else np.nan


def bind(left, right):
    assert left.barcode.is_unique and right.barcode.is_unique
    assert set(left.barcode) == set(right.barcode)
    return left.merge(
        right, on="barcode", how="left", validate="one_to_one", suffixes=("", "_reference")
    )


def selections(d, domain, method):
    if domain == "frozen_singlet":
        qc = d.frozen_QC.to_numpy() & (d.scDblFinder_class == "singlet").to_numpy()
        rd = "frozen_QC"
    else:
        qc = d[domain].to_numpy(bool)
        rd = domain
    if method == "M4_anchor":
        positive = d.M4_anchor_identity.to_numpy(bool)
        rejected = np.zeros(len(d), bool)
    elif method.startswith("CellTypist"):
        positive = d[method + "_identity"].to_numpy(bool)
        rejected = d[method + "_label"].isin(["unknown", "zero_counts"]).to_numpy()
    else:
        col = "SingleR_label" if method == "SingleR_raw" else "SingleR_pruned_" + rd
        if col not in d:
            return qc, None, None
        positive = (d[col] == "Neutrophils").to_numpy()
        rejected = d[col].isin(["unknown", "zero_counts", "QC_fail"]).to_numpy()
    return qc, positive, rejected


def main():
    qcrows = []
    metric = []
    flow = []
    abc = []
    coverage = []
    readiness = []
    source_check = []
    lineages = []
    refs = pd.read_csv(S / "audit/hatje_flow_reference_medians.tsv", sep="\t")
    auth = pd.read_csv(S / "audit/hatje_author_cached_fractions.tsv", sep="\t")
    for p in sorted((P / "inputs").iterdir()):
        if not (p / "ready.json").exists():
            continue
        info = json.loads((p / "ready.json").read_text())
        dataset = info["dataset"]
        sid = info["sample"]
        rna = P / "rna" / (p.name + ".tsv.gz")
        sr = P / "R_results" / p.name / "SingleR.tsv.gz"
        db = P / "R_results" / p.name / "scDblFinder.tsv.gz"
        readiness.append(
            dict(
                dataset=dataset,
                sample=sid,
                RNA=rna.exists(),
                SingleR=sr.exists(),
                doublets=db.exists(),
            )
        )
        if not rna.exists():
            continue
        d = pd.read_csv(rna, sep="\t", low_memory=False)
        if sr.exists():
            d = bind(d, pd.read_csv(sr, sep="\t"))
        if db.exists():
            d = bind(d, pd.read_csv(db, sep="\t"))
        else:
            d["scDblFinder_class"] = "not_run_yet"
        donor = str(d.donor.iloc[0])
        domains = DOMAINS + (["frozen_singlet"] if db.exists() else [])
        # Overlapping QC reasons, with mutually exclusive first-failure counts alongside.
        q0 = d.umi < 300
        q1 = d.detected_genes < 200
        q2 = d.mt_pct > 20
        base = dict(
            dataset=dataset,
            sample=sid,
            donor=donor,
            provided=len(d),
            frozen_QC=int(d.frozen_QC.sum()),
            alternative_QC=int(d.alternative_QC.sum()),
            fail_UMI_lt300=int(q0.sum()),
            fail_genes_lt200=int(q1.sum()),
            fail_mito_gt20=int(q2.sum()),
            first_fail_UMI=int(q0.sum()),
            first_fail_genes=int((~q0 & q1).sum()),
            first_fail_mito=int((~q0 & ~q1 & q2).sum()),
            relaxed_fail_genes_lt100=int((d.detected_genes < 100).sum()),
            relaxed_fail_genes_gt2500=int((d.detected_genes > 2500).sum()),
            relaxed_fail_mito_ge10=int((d.mt_pct >= 10).sum()),
            doublet_flags=int((d.scDblFinder_class == "doublet").sum()),
            doublet_singlets=int((d.scDblFinder_class == "singlet").sum()),
            doublet_runtime_failures=int((d.scDblFinder_class == "runtime_failure").sum()),
            doublet_not_evaluated=int((~d.scDblFinder_class.isin(["singlet", "doublet"])).sum()),
        )
        qcrows.append(base)
        if dataset in ["kwok", "plaque"]:
            ref = pd.read_csv(P / "references" / (p.name + ".tsv.gz"), sep="\t")
            d = bind(d, ref[["barcode", "protein_reference", "mixed_lineage_flag"]])
            pos = (d.protein_reference == "positive").to_numpy()
            neg = (d.protein_reference == "negative").to_numpy()
            unk = ~(pos | neg)
            plow = 100 * pos.mean()
            phigh = 100 * (pos | unk).mean()
            padj = 100 * frac(pos.sum(), (pos | neg).sum())
            for domain in domains:
                for method in METHODS:
                    qc, pred, reject = selections(d, domain, method)
                    if pred is None:
                        continue
                    accepted = qc & pred
                    assessed = qc & ~reject
                    row = dict(
                        dataset=dataset,
                        sample=sid,
                        donor=donor,
                        domain=domain,
                        method=method,
                        n_provided=len(d),
                        n_qc=int(qc.sum()),
                        n_method_accepted=int(accepted.sum()),
                        method_percent=100 * frac(accepted.sum(), qc.sum()),
                        method_rejected=int((qc & reject).sum()),
                        method_coverage=frac(assessed.sum(), qc.sum()),
                        reference_positive=int(pos.sum()),
                        reference_negative=int(neg.sum()),
                        reference_unknown=int(unk.sum()),
                        reference_coverage=frac((pos | neg).sum(), len(d)),
                        reference_lower_percent=plow,
                        reference_upper_percent=phigh,
                        reference_adjudicated_percent=padj,
                        reference_positive_retained=int((pos & qc).sum()),
                        reference_negative_retained=int((neg & qc).sum()),
                        positive_QC_retention=frac((pos & qc).sum(), pos.sum()),
                        negative_QC_retention=frac((neg & qc).sum(), neg.sum()),
                        tp=int((pos & accepted).sum()),
                        fp=int((neg & accepted).sum()),
                        tn_assigned=int((neg & qc & ~pred & ~reject).sum()),
                        positive_rejected=int((pos & qc & reject).sum()),
                        negative_rejected=int((neg & qc & reject).sum()),
                        sensitivity_end_to_end=frac((pos & accepted).sum(), pos.sum()),
                        sensitivity_conditional_QC=frac((pos & accepted).sum(), (pos & qc).sum()),
                        FPR_end_to_end=frac((neg & accepted).sum(), neg.sum()),
                        FPR_conditional_QC=frac((neg & accepted).sum(), (neg & qc).sum()),
                        specificity_conditional_assigned=frac(
                            (neg & qc & ~pred & ~reject).sum(), (neg & qc & ~reject).sum()
                        ),
                        protein_positive_recovery_lower_percent=100
                        * frac((pos & accepted).sum(), len(d)),
                    )
                    est = row["method_percent"]
                    row["minimum_composition_error_pp"] = (
                        max(plow - est, est - phigh, 0) if np.isfinite(est) else np.nan
                    )
                    row["maximum_composition_error_pp"] = (
                        max(abs(est - plow), abs(est - phigh)) if np.isfinite(est) else np.nan
                    )
                    metric.append(row)
            # External authors' joint annotation is only a descriptive reconciliation, never truth.
            if dataset == "kwok":
                for lab, z in d.groupby("broad_annot", dropna=False):
                    lineages.append(
                        dict(
                            dataset=dataset,
                            sample=sid,
                            author_label=lab,
                            n=len(z),
                            protein_positive=int((z.protein_reference == "positive").sum()),
                            protein_negative=int((z.protein_reference == "negative").sum()),
                            protein_unknown=int((z.protein_reference == "unknown").sum()),
                        )
                    )
        elif dataset == "hatje":
            tissue = d.tissue.iloc[0]
            technology = d.technology.iloc[0]
            r = refs[(refs.donor == donor) & (refs.tissue == tissue)]
            assert len(r) == 1
            refpercent = float(r.percent.iloc[0])
            rawauthor = 100 * (d.celltype2 == "neutrophil").mean()
            ca = auth[
                (auth.donor == donor)
                & (auth.tissue == tissue)
                & (auth.method == technology)
                & (auth.celltype == "neutrophil")
            ]
            source_check.append(
                dict(
                    sample=sid,
                    author_recomputed_all_cells=rawauthor,
                    cached=float(ca.percent.iloc[0]) if len(ca) == 1 else np.nan,
                    abs_difference=abs(rawauthor - float(ca.percent.iloc[0]))
                    if len(ca) == 1
                    else np.nan,
                )
            )
            for denominator in ["nonplatelet", "all_author_cells"]:
                denbase = (
                    d.cd45_domain.to_numpy(bool)
                    if denominator == "nonplatelet"
                    else np.ones(len(d), bool)
                )
                for domain in domains:
                    for method in METHODS + ["Author_annotation"]:
                        if method == "Author_annotation":
                            qc, _, _ = selections(d, domain, "M4_anchor")
                            pred = (d.celltype2 == "neutrophil").to_numpy()
                            reject = np.zeros(len(d), bool)
                        else:
                            qc, pred, reject = selections(d, domain, method)
                        if pred is None:
                            continue
                        den = denbase & qc
                        est = 100 * frac((den & pred).sum(), den.sum())
                        flow.append(
                            dict(
                                sample=sid,
                                donor=donor,
                                technology=technology,
                                tissue=tissue,
                                denominator=denominator,
                                domain=domain,
                                method=method,
                                provided=len(d),
                                eligible=int(den.sum()),
                                neutrophil_called=int((den & pred).sum()),
                                rejected=int((den & reject).sum()),
                                estimate_percent=est,
                                flow_percent=refpercent,
                                bias_pp=est - refpercent,
                                absolute_error_pp=abs(est - refpercent),
                                nonplatelet_source_eligibility=True,
                            )
                        )
        elif dataset == "abc":
            for subtype, z in d.groupby("sort_subtype", dropna=False):
                truth = z.physical_truth.iloc[0]
                for domain in domains:
                    for method in METHODS:
                        qc, pred, reject = selections(z, domain, method)
                        if pred is None:
                            continue
                        abc.append(
                            dict(
                                sample=sid,
                                donor=donor,
                                subtype=subtype,
                                physical_truth=truth,
                                domain=domain,
                                method=method,
                                provided=len(z),
                                qc=int(qc.sum()),
                                called=int((qc & pred).sum()),
                                rejected=int((qc & reject).sum()),
                                detection_all=frac((qc & pred).sum(), len(z)),
                                detection_QC=frac((qc & pred).sum(), qc.sum()),
                            )
                        )
        del d
    pd.DataFrame(qcrows).to_csv(O / "QC_by_sample.tsv", sep="\t", index=False)
    pd.DataFrame(readiness).to_csv(O / "completion_by_sample.tsv", sep="\t", index=False)
    f = pd.DataFrame(flow)
    f.to_csv(O / "hatje_sample_errors.tsv", sep="\t", index=False)
    pd.DataFrame(source_check).to_csv(
        O / "hatje_author_fraction_reconciliation.tsv", sep="\t", index=False
    )
    if len(f):
        # Balanced biological-donor summaries: preparation/library count is never the inferential n.
        donor = f.groupby(
            ["denominator", "domain", "method", "donor", "tissue"], as_index=False
        ).agg(
            MAE_pp=("absolute_error_pp", "mean"),
            bias_pp=("bias_pp", "mean"),
            preparations=("sample", "nunique"),
        )
        donor.to_csv(O / "hatje_donor_errors.tsv", sep="\t", index=False)
        rows = []
        for exclude2 in [False, True]:
            ff = f[f.donor != "Donor2"] if exclude2 else f
            for keys, dd in ff.groupby(["denominator", "domain", "method", "tissue", "technology"]):
                row = dict(zip(["denominator", "domain", "method", "tissue", "technology"], keys))
                row.update(
                    exclude_donor2=exclude2,
                    n_donors=dd.donor.nunique(),
                    MAE_pp=dd.absolute_error_pp.mean(),
                    bias_pp=dd.bias_pp.mean(),
                    max_error_pp=dd.absolute_error_pp.max(),
                )
                rows.append(row)
        pd.DataFrame(rows).to_csv(O / "hatje_error_summary.tsv", sep="\t", index=False)
        cmp = []
        for keys, g in donor.groupby(["denominator", "domain", "tissue"]):
            wide = g.pivot(index="donor", columns="method", values="MAE_pp")
            for a, b in itertools.combinations([c for c in METHODS if c in wide], 2):
                z = wide[[a, b]].dropna()
                delta = z[a] - z[b]
                cmp.append(
                    dict(zip(["denominator", "domain", "tissue"], keys))
                    | dict(
                        method_A=a,
                        method_B=b,
                        n_donors=len(z),
                        mean_MAE_A_minus_B=delta.mean(),
                        donors_A_lower=int((delta < 0).sum()),
                        donors_B_lower=int((delta > 0).sum()),
                    )
                )
        pd.DataFrame(cmp).to_csv(O / "hatje_paired_method_comparison.tsv", sep="\t", index=False)
    m = pd.DataFrame(metric)
    m.to_csv(O / "protein_method_metrics_by_sample.tsv", sep="\t", index=False)
    pd.DataFrame(lineages).to_csv(
        O / "kwok_joint_annotation_context_only.tsv", sep="\t", index=False
    )
    if len(m):
        # Sample-level summaries with separate sample and participant counts.
        summ = []
        for keys, g in m.groupby(["dataset", "domain", "method"]):
            row = dict(zip(["dataset", "domain", "method"], keys))
            row.update(
                n_samples=len(g),
                n_participants=g.donor.nunique(),
                total_reference_positive=int(g.reference_positive.sum()),
                total_reference_negative=int(g.reference_negative.sum()),
                pooled_sensitivity_end_to_end=frac(g.tp.sum(), g.reference_positive.sum()),
                pooled_FPR_conditional_QC=frac(g.fp.sum(), g.reference_negative_retained.sum()),
            )
            for v in [
                "sensitivity_end_to_end",
                "sensitivity_conditional_QC",
                "FPR_conditional_QC",
                "reference_coverage",
                "method_coverage",
                "positive_QC_retention",
                "minimum_composition_error_pp",
            ]:
                row["median_" + v] = g[v].median()
            # Equal participant weighting accounts for convalescent repeat samples.
            per = g.groupby("donor").agg(
                sens=("sensitivity_end_to_end", "mean"), fpr=("FPR_conditional_QC", "mean")
            )
            row["participant_mean_sensitivity"] = per.sens.mean()
            row["participant_mean_FPR"] = per.fpr.mean()
            summ.append(row)
        pd.DataFrame(summ).to_csv(O / "protein_method_summary.tsv", sep="\t", index=False)
        pairs = pd.read_csv(S / "audit/kwok_acute_recovery_pairs.tsv", sep="\t")
        pr = []
        for _, pair in pairs.iterrows():
            for domain in sorted(m.domain.unique()):
                for method in METHODS:
                    a = m[
                        (m.dataset == "kwok")
                        & (m["sample"] == pair.acute_id)
                        & (m.domain == domain)
                        & (m.method == method)
                    ]
                    b = m[
                        (m.dataset == "kwok")
                        & (m["sample"] == pair.recovery_id)
                        & (m.domain == domain)
                        & (m.method == method)
                    ]
                    if len(a) != 1 or len(b) != 1:
                        continue
                    a = a.iloc[0]
                    b = b.iloc[0]
                    delta = b.method_percent - a.method_percent
                    low = b.reference_lower_percent - a.reference_upper_percent
                    high = b.reference_upper_percent - a.reference_lower_percent
                    refdelta = b.reference_adjudicated_percent - a.reference_adjudicated_percent
                    bound_dir = (
                        "decrease"
                        if high < 0
                        else ("increase" if low > 0 else "not_resolved_by_bounds")
                    )
                    direction = (
                        "increase" if delta > 0 else ("decrease" if delta < 0 else "no_change")
                    )
                    pr.append(
                        dict(
                            patient=pair.patient_id,
                            domain=domain,
                            method=method,
                            same_batch=pair.acute_batch == pair.recovery_batch,
                            acute_batch=pair.acute_batch,
                            recovery_batch=pair.recovery_batch,
                            acute_method_percent=a.method_percent,
                            recovery_method_percent=b.method_percent,
                            method_change_pp=delta,
                            acute_protein_lower=a.reference_lower_percent,
                            acute_protein_upper=a.reference_upper_percent,
                            recovery_protein_lower=b.reference_lower_percent,
                            recovery_protein_upper=b.reference_upper_percent,
                            protein_change_lower_pp=low,
                            protein_change_upper_pp=high,
                            protein_bound_direction=bound_dir,
                            method_direction=direction,
                            bound_direction_agreement=(direction == bound_dir)
                            if bound_dir != "not_resolved_by_bounds"
                            else np.nan,
                            protein_adjudicated_change_pp=refdelta,
                            adjudicated_point_direction_agreement=np.sign(delta)
                            == np.sign(refdelta),
                            adjudicated_point_error_pp=abs(delta - refdelta),
                            acute_reference_coverage=a.reference_coverage,
                            recovery_reference_coverage=b.reference_coverage,
                            acute_sensitivity=a.sensitivity_end_to_end,
                            recovery_sensitivity=b.sensitivity_end_to_end,
                            sensitivity_change_pp=100
                            * (b.sensitivity_end_to_end - a.sensitivity_end_to_end),
                            protein_positive_lower_change_pp=b.reference_lower_percent
                            - a.reference_lower_percent,
                            recognized_protein_positive_change_pp=b.protein_positive_recovery_lower_percent
                            - a.protein_positive_recovery_lower_percent,
                        )
                    )
        pairsout = pd.DataFrame(pr)
        pairsout.to_csv(O / "kwok_all_patient_pairs.tsv", sep="\t", index=False)
        rr = []
        for (domain, method), g in pairsout.groupby(["domain", "method"]):
            for same in [False, True]:
                z = g[g.same_batch] if same else g
                known = z[z.protein_bound_direction != "not_resolved_by_bounds"]
                rr.append(
                    dict(
                        domain=domain,
                        method=method,
                        same_batch_only=same,
                        n_pairs=len(z),
                        mean_method_change_pp=z.method_change_pp.mean(),
                        median_method_change_pp=z.method_change_pp.median(),
                        method_decrease_pairs=int((z.method_change_pp < 0).sum()),
                        mean_protein_change_lower_pp=z.protein_change_lower_pp.mean(),
                        mean_protein_change_upper_pp=z.protein_change_upper_pp.mean(),
                        bound_direction_resolved_pairs=len(known),
                        bound_direction_agreement_pairs=int(known.bound_direction_agreement.sum()),
                        conditional_point_agreement_pairs=int(
                            z.adjudicated_point_direction_agreement.sum()
                        ),
                        conditional_point_MAE_pp=z.adjudicated_point_error_pp.mean(),
                        mean_sensitivity_change_pp=z.sensitivity_change_pp.mean(),
                    )
                )
        pd.DataFrame(rr).to_csv(O / "kwok_patient_pair_summary.tsv", sep="\t", index=False)
    a = pd.DataFrame(abc)
    a.to_csv(O / "abc_by_donor_subtype.tsv", sep="\t", index=False)
    if len(a):
        ab = a.groupby(["physical_truth", "domain", "method"], as_index=False).agg(
            n_donor_aliases=("donor", "nunique"),
            provided=("provided", "sum"),
            qc=("qc", "sum"),
            called=("called", "sum"),
            rejected=("rejected", "sum"),
        )
        ab["detection_all"] = ab.called / ab.provided
        ab["detection_QC"] = ab.called / ab.qc
        ab.to_csv(O / "abc_control_summary.tsv", sep="\t", index=False)
    state = pd.DataFrame(readiness)
    summary = {
        "samples_expected": len(state),
        "RNA_completed": int(state.RNA.sum()),
        "SingleR_completed": int(state.SingleR.sum()),
        "doublet_completed": int(state.doublets.sum()),
        "all_complete": bool(state[["RNA", "SingleR", "doublets"]].all().all()),
        "protein_reference_files": len(list((P / "references").glob("*__*.tsv.gz"))),
        "rows_in_analysis": int(pd.DataFrame(qcrows).provided.sum()),
    }
    (O / "aggregation_status.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
