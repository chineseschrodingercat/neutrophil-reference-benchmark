import gc
import json
import os
import sys
import time
from pathlib import Path

for k in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"]:
    os.environ[k] = "2"
import numpy as np
import pandas as pd
from scipy import sparse

P = Path(__file__).resolve().parent
DEPTH_DIR = P.parent / "depth"
sys.path.insert(0, str(DEPTH_DIR))
sys.path.insert(0, str(P.parent / "markers/deps"))
from annotate_locked import (
    ANCHORS,
    CANDIDATES,
    MARKER_DIR,
    MARKERS,
    NEUT_LABELS,
    Model,
    candidate,
    exact_shared_predict,
    hashes,
    marker_hits,
)
from threadpoolctl import threadpool_limits


def main():
    hashes()
    models = {
        "CellTypist_Low": Model.load(
            (MARKER_DIR / "reference_model/Immune_All_Low.pkl").as_posix()
        ),
        "CellTypist_High": Model.load(
            (P.parent / "markers/reference_model/Immune_All_High.pkl").as_posix()
        ),
    }
    datasets = sys.argv[1:] or ["hatje", "kwok", "abc", "plaque"]
    for dataset in datasets:
        for p in sorted((P / "inputs").glob(dataset + "__*")):
            if not (p / "ready.json").exists():
                continue
            target = P / "rna" / (p.name + ".tsv.gz")
            if target.exists():
                continue
            st = time.time()
            x = sparse.load_npz(p / "counts.npz").tocsc()
            names = (p / "genes.tsv").read_text().splitlines()
            d = pd.read_csv(p / "cells.tsv.gz", sep="\t")
            mp = {g: [i] for i, g in enumerate(names)}
            for name, panel in MARKERS.items():
                d[("neut" if name == "neutrophil" else name) + "_hits"] = marker_hits(x, mp, panel)
            for g in ANCHORS:
                d["hit_" + g] = marker_hits(x, mp, (g,))
            d["M4_anchor_identity"] = candidate(
                d, next(s for s in CANDIDATES if s[0] == "M4_anchor")
            )
            # Every source-provided cell is classified; masks are applied later without changing labels.
            ok = d.umi.to_numpy() > 0
            feature_overlap = {}
            for label, model in models.items():
                feature_overlap[label] = len(set(names) & set(model.classifier.features))
                assert feature_overlap[label] > 0
                labs = np.full(len(d), "zero_counts", object)
                conf = np.full(len(d), np.nan)
                # Exact predictions are independent of query size; chunks avoid large dense decision arrays.
                for start in range(0, len(d), 10000):
                    ix = np.arange(start, min(start + 10000, len(d)))
                    q = ok[ix]
                    if q.any():
                        with threadpool_limits(limits=2):
                            ll, cc = exact_shared_predict(
                                x[:, ix], names, d.umi.to_numpy()[ix], q, model
                            )
                        labs[ix[q]] = ll
                        conf[ix[q]] = cc
                d[label + "_label"] = labs
                d[label + "_confidence"] = conf
                d[label + "_identity"] = np.isin(labs, list(NEUT_LABELS))
            d.to_csv(target, sep="\t", index=False)
            (P / "rna" / (p.name + ".json")).write_text(
                json.dumps(
                    {
                        "sample": p.name,
                        "rows": len(d),
                        "feature_overlap": feature_overlap,
                        "markers_present": sorted(set(names) & set(MARKERS["neutrophil"])),
                        "seconds": time.time() - st,
                    },
                    indent=2,
                )
                + "\n"
            )
            print(
                "RNA_DONE", p.name, "n", len(d), "seconds", round(time.time() - st, 1), flush=True
            )
            del x, d
            gc.collect()
    hashes()


if __name__ == "__main__":
    main()
