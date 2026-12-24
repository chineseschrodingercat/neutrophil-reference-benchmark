"""RNA marker sets and exact symbol counts used in the annotation benchmark."""

import numpy as np
from scipy import sparse

NEUT_LABELS = {"Neutrophils", "Granulocytes", "Neutrophil-myeloid progenitor"}
MARKERS = {
    "neutrophil": (
        "FCGR3B",
        "CSF3R",
        "CXCR2",
        "CEACAM8",
        "FPR1",
        "LTF",
        "MPO",
        "ELANE",
        "MMP8",
        "MMP9",
    ),
    "T": ("CD3D", "CD3E", "TRAC", "IL7R", "CD8A"),
    "NK": ("NKG7", "GNLY", "PRF1", "KLRD1"),
    "B": ("MS4A1", "CD79A", "CD79B"),
    "epithelial": ("EPCAM", "KRT8", "KRT18", "KRT19"),
    "erythroid": ("HBA1", "HBA2", "HBB", "ALAS2"),
    "monocyte": ("CD14", "FCGR3A", "MS4A7"),
}


def marker_hits(
    counts: sparse.csc_matrix, mapping: dict[str, list[int]], symbols: tuple[str, ...]
) -> np.ndarray:
    hits = np.zeros(counts.shape[1], dtype=np.uint8)
    for symbol in symbols:
        indexes = mapping.get(symbol, [])
        if indexes:
            hits += np.asarray(counts[indexes, :].sum(axis=0)).ravel() > 0
    return hits
