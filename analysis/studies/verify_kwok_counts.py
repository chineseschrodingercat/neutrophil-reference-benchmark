import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io as sio

sys.stdout.reconfigure(encoding="utf-8")
P = Path(__file__).resolve().parent
k = P / "kwok"
prefix = "Kwok-et-al_2023_BD-Rhapsody_whole-blood_"
m = pd.read_csv(k / (prefix + "cell-metadata.tsv"), sep="\t", index_col=0, low_memory=False)
genes = (k / (prefix + "RNA-counts_features.tsv")).read_text().splitlines()
print("Reading RNA matrix for structural and count checks", flush=True)
x = sio.mmread(k / (prefix + "RNA-counts.mtx"))
print("RNA shape", x.shape, "nonzero", x.nnz, flush=True)
totals = np.bincount(x.col, weights=x.data, minlength=x.shape[1])
detected = np.bincount(x.col, weights=(x.data > 0), minlength=x.shape[1])
expected = m.nCount_RNA.to_numpy()
r = {
    "shape": list(x.shape),
    "features": len(genes),
    "cells": len(m),
    "nonzero": x.nnz,
    "nonnegative": bool(np.all(x.data >= 0)),
    "integer_values": bool(np.all(x.data == np.floor(x.data))),
    "feature_shape_match": len(genes) == x.shape[0],
    "cell_shape_match": len(m) == x.shape[1],
    "RNA_UMI_match_all": bool(np.array_equal(totals, expected)),
    "RNA_UMI_max_difference": float(np.max(np.abs(totals - expected))),
    "RNA_detected_gene_match_all": bool(np.array_equal(detected, m.nFeature_RNA.to_numpy())),
}
(P / "audit/kwok_RNA_count_verification.json").write_text(json.dumps(r, indent=2))
print(json.dumps(r), flush=True)
