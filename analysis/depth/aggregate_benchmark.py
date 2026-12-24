"""Rebuild Fig. 2a,b using the seven enriched libraries and their current accepted calls.
The source-specific alternative cell call and historical classifier comparisons are separate studies."""

import json
from pathlib import Path

import numpy as np
import pandas as pd

P = Path(__file__).resolve().parent
methods = ["M4_anchor", "CellTypist_Low", "CellTypist_High", "SingleR_pruned"]


def table(p):
    d = pd.read_csv(p, sep="\t", low_memory=False)
    assert d.barcode.is_unique and not d.barcode.isna().any()
    return d


def run():
    raw = json.loads((P / "sample_manifest.json").read_text("utf8"))
    assert len(raw) == 7 and {s["GSM"] for s in raw} == {f"GSM{k}" for k in range(5676978, 5676985)}
    a = []
    b = []
    for s in raw:
        gsm = s["GSM"]
        t = s["title"]
        assert s["study"] == "GSE188288" and t.startswith("Neut_")
        meta = dict(study=s["study"], GSM=gsm, title=t, donor=t.split("_")[1], preparation="Neut")
        sr = P / "R_results" / gsm
        if not (sr / "SingleR_depth1.tsv.gz").exists():
            sr = P / "R_results_additional" / gsm
        for depth in [1.0, 0.5, 0.25]:
            old = table(P / "annotations" / (gsm + f"_depth{depth}.tsv.gz"))
            new = table(sr / f"SingleR_depth{depth:g}.tsv.gz")
            assert old.barcode.equals(new.barcode)
            qc = old.qc_pass_at_depth.to_numpy(bool)
            assert np.array_equal(qc, new.SingleR_label.ne("QC_fail").to_numpy())
            if depth == 1.0:
                initial = qc.copy()
                keys = old.barcode.copy()
            assert old.barcode.equals(keys)
            for name in methods:
                sr_used = name == "SingleR_pruned"
                calls = (
                    new.SingleR_pruned.eq("Neutrophils").to_numpy()
                    if sr_used
                    else old[name + "_accepted"].to_numpy(bool)
                )
                assert not (calls & ~qc).any()
                n = int(initial.sum())
                accepted = int((calls & initial).sum())
                if depth == 1.0:
                    a.append(
                        dict(
                            **meta,
                            stratum="frozen_QC",
                            method=name,
                            n_denominator=n,
                            n_neutrophil_calls=accepted,
                            fraction=accepted / n,
                            n_rejected_or_other=n - accepted,
                            n_native_unknown=int(
                                (initial & new.SingleR_pruned.eq("unknown").to_numpy()).sum()
                            )
                            if sr_used
                            else 0,
                        )
                    )
                b.append(
                    dict(
                        **meta,
                        molecule_fraction=depth,
                        method=name,
                        n_original_frozen_qc=n,
                        n_qc_at_depth=int(qc.sum()),
                        n_qc_at_depth_from_original=int((initial & qc).sum()),
                        n_neut_at_depth=int(calls.sum()),
                        n_neut_from_original_qc=accepted,
                        conditional_fraction=float(calls[qc].mean()) if qc.any() else np.nan,
                        unconditional_fraction_original_qc=accepted / n,
                    )
                )
    a, b = pd.DataFrame(a), pd.DataFrame(b)
    assert len(a) == 28 and len(b) == 84 and a.groupby("method").n_denominator.sum().eq(43643).all()
    out = P / "tables"
    out.mkdir(exist_ok=True)
    for d, n, fig in [
        (a, "method_comparison_by_library", "Figure2_A"),
        (b, "depth_by_library", "Figure2_B"),
    ]:
        d.to_csv(out / (n + ".tsv"), sep="\t", index=False)
        d.to_csv(out / (fig + ".tsv"), sep="\t", index=False)
    print("Libraries", len(raw), "cells", 43643, "panel rows", len(a), len(b))
    print(
        (
            100
            * b.groupby(["method", "molecule_fraction"])
            .unconditional_fraction_original_qc.median()
            .unstack()
        )
        .round(6)
        .to_string()
    )


if __name__ == "__main__":
    run()
