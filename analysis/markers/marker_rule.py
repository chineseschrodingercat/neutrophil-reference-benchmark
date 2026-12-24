"""Candidate rules evaluated on the separate training controls. Only M4_anchor is used here."""

import numpy as np
import pandas as pd

ANCHORS = ("FCGR3B", "CSF3R", "CXCR2", "CEACAM8", "LTF")
COMPETITORS = ("T", "NK", "B", "epithelial", "erythroid")
CANDIDATES = [
    ("M2", 2, 0, 2, False),
    ("M3", 3, 0, 2, False),
    ("M3_no_mono", 3, 0, 0, False),
    ("M3_anchor", 3, 1, 2, False),
    ("M3_anchor_no_mono", 3, 1, 0, False),
    ("M4_anchor", 4, 1, 2, False),
    ("M4_anchor_no_mono", 4, 1, 0, False),
    ("M3_two_anchors", 3, 2, 2, False),
    ("M3_two_anchors_no_mono", 3, 2, 0, False),
]


def candidate(frame: pd.DataFrame, spec) -> np.ndarray:
    _, min_neut, min_anchor, mono_max, _ = spec
    anchor = frame[[f"hit_{g}" for g in ANCHORS]].sum(axis=1).to_numpy()
    other = np.logical_or.reduce([frame[f"{p}_hits"].to_numpy() >= 2 for p in COMPETITORS])
    mono = (
        frame.monocyte_hits.to_numpy() > mono_max
        if mono_max == 0
        else frame.monocyte_hits.to_numpy() >= mono_max
    )
    return (frame.neut_hits.to_numpy() >= min_neut) & (anchor >= min_anchor) & ~mono & ~other
