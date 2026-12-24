import gc
import gzip
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import io, sparse

ROOT = Path(__file__).resolve().parent
out = ROOT / "R_inputs"
out.mkdir(exist_ok=True)
for s in json.loads((ROOT / "sample_manifest.json").read_text()):
    gsm = s["GSM"]
    p = ROOT / "prepared" / gsm
    if not p.exists():
        continue
    q = out / gsm
    q.mkdir(exist_ok=True)
    if (q / "ready.json").exists() and (q / "candidates_depth0.25.mtx.gz").exists():
        continue
    genes = pd.read_csv(p / "genes.tsv", sep="\t").gene.astype(str).to_numpy()
    f = pd.read_csv(p / "cells.tsv.gz", sep="\t")
    x = sparse.load_npz(p / "counts.npz").tocsc()
    if not (q / "candidates.mtx.gz").exists():
        with gzip.open(q / "candidates.mtx.gz", "wb", compresslevel=1) as g:
            io.mmwrite(g, x)
    for fraction in [0.5, 0.25]:
        if (q / ("candidates_depth" + str(fraction) + ".mtx.gz")).exists():
            continue
        seed = 120918 + int(hashlib.sha256((gsm + str(fraction)).encode()).hexdigest()[:8], 16)
        rng = np.random.default_rng(seed)
        xx = x.copy()
        xx.data = rng.binomial(xx.data.astype(np.int64), fraction).astype(np.int32)
        xx.eliminate_zeros()
        with gzip.open(
            q / ("candidates_depth" + str(fraction) + ".mtx.gz"), "wb", compresslevel=1
        ) as g:
            io.mmwrite(g, xx)
        del xx
    f.to_csv(q / "candidate_metadata.tsv", sep="\t", index=False)
    pd.Series(genes).to_csv(q / "genes.tsv", sep="\t", index=False, header=False)
    if s["study"] == "GSE188288":
        source = ROOT / "source_raw" / s["files"][0].rsplit("/", 1)[-1]
        with h5py.File(source) as h:
            m = h["matrix"]
            raw = sparse.csc_matrix(
                (m["data"][:], m["indices"][:], m["indptr"][:]), shape=tuple(m["shape"][:])
            )
            totals = np.asarray(raw.sum(axis=0)).ravel()
            background = np.flatnonzero((totals > 0) & (totals <= 100))
            background_n = len(background)
            if len(background) > 50000:
                rng = np.random.default_rng(120918 + int(gsm[3:]))
                background = np.sort(rng.choice(background, 50000, replace=False))
            nz = np.unique(np.concatenate([np.flatnonzero(totals >= 100), background]))
            raw = raw[:, nz]
            original = np.asarray([v.decode() for v in m["features/name"][:]])
            index = {g: i for i, g in enumerate(genes)}
            a = sparse.csr_matrix(
                (
                    np.ones(len(original), np.int32),
                    ([index[g] for g in original], np.arange(len(original))),
                ),
                shape=(len(genes), len(original)),
            )
            raw = (a @ raw).tocsc()
            raw.eliminate_zeros()
            with gzip.open(q / "all_nonzero_droplets.mtx.gz", "wb", compresslevel=1) as g:
                io.mmwrite(g, raw)
            pd.Series(nz).to_csv(
                q / "all_nonzero_raw_indices.tsv", sep="\t", index=False, header=False
            )
            (q / "ambient_background_sampling.json").write_text(
                json.dumps(
                    {
                        "available_UMI_1_to100": background_n,
                        "sampled_background": len(background),
                        "seed": 120918 + int(gsm[3:]),
                        "all_candidates_UMI_ge100_retained": True,
                    }
                )
                + "\n"
            )
            del raw
    (q / "ready.json").write_text(
        json.dumps(
            {
                "GSM": gsm,
                "study": s["study"],
                "title": s["title"],
                "has_unfiltered_droplets": s["study"] == "GSE188288",
            }
        )
        + "\n"
    )
    print("R input ready", gsm, len(f), flush=True)
    del x
    gc.collect()
