import gc
import gzip
import json
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import io, sparse

ROOT = Path(__file__).resolve().parent
RAW = ROOT / "source_raw"
OUT = ROOT / "prepared"
OUT.mkdir(exist_ok=True)


def decode(a):
    return np.asarray([x.decode() if isinstance(x, bytes) else str(x) for x in a])


def summarize(mat, names):
    mat = mat.tocsc()
    mat.sum_duplicates()
    mat.eliminate_zeros()
    umi = np.asarray(mat.sum(axis=0)).ravel().astype(np.int64)
    genes = np.diff(mat.indptr)
    mt = np.asarray(mat[np.char.startswith(names.astype(str), "MT-")].sum(axis=0)).ravel()
    pct = np.divide(100.0 * mt, umi, out=np.zeros(len(umi)), where=umi > 0)
    return mat, umi, genes, pct


def read_sample(s):
    files = [RAW / u.rsplit("/", 1)[-1] for u in s["files"]]
    if files[0].suffix == ".h5":
        with h5py.File(files[0]) as f:
            h = f["matrix"]
            names = decode(h["features/name"][:])
            typ = decode(h["features/feature_type"][:])
            mat = sparse.csc_matrix(
                (h["data"][:], h["indices"][:], h["indptr"][:]), shape=tuple(h["shape"][:])
            )
            mat = mat[typ == "Gene Expression"]
            names = names[typ == "Gene Expression"]
            mat, umi, genes, pct = summarize(mat, names)
            # Reading millions of empty barcode strings is unnecessary; indices retain raw provenance.
            kept = np.flatnonzero(umi >= 100)
            # Coalesced contiguous reads avoid millions of HDF5 point selections.
            bcs = []
            for start in range(0, mat.shape[1], 100000):
                ix = kept[(kept >= start) & (kept < start + 100000)]
                if len(ix):
                    bcs.extend(decode(h["barcodes"][start : start + 100000])[ix - start])
            ambient = np.asarray(mat[:, (umi > 0) & (umi <= 100)].sum(axis=1)).ravel()
            info = {
                "raw_barcodes": mat.shape[1],
                "nonzero_barcodes": int((umi > 0).sum()),
                "umi_lt100": int((umi < 100).sum()),
                "feature_types": dict(
                    zip(*[x.tolist() for x in np.unique(typ, return_counts=True)])
                ),
            }
            mat = mat[:, kept]
            umi = umi[kept]
            genes = genes[kept]
            pct = pct[kept]
    else:
        matrix = next(f for f in files if "matrix.mtx" in f.name)
        feature = next(f for f in files if "features.tsv" in f.name)
        barcode = next(f for f in files if "barcodes.tsv" in f.name)
        with gzip.open(matrix, "rb") as f:
            mat = io.mmread(f).tocsc()
        feats = pd.read_csv(feature, sep="\t", header=None)
        names = feats[1].astype(str).to_numpy()
        # These GEO feature files repeat Ensembl IDs in BOTH columns.
        # Resolve by an observed identifier-to-symbol table, never by expression.
        ref = RAW / "GSM5676978_Neut_F1_sc_50K.h5"
        with h5py.File(ref) as h:
            ids = decode(h["matrix/features/id"][:])
            symbols = decode(h["matrix/features/name"][:])
        pairs = pd.DataFrame({"ensembl_id": ids, "gene_symbol": symbols}).drop_duplicates()
        ambiguous = pairs.ensembl_id[pairs.ensembl_id.duplicated(keep=False)]
        pairs = pairs[~pairs.ensembl_id.isin(ambiguous)]
        mp = dict(zip(pairs.ensembl_id, pairs.gene_symbol))
        original = names.copy()
        names = np.asarray([mp.get(g.split(".")[0], g) for g in names])
        pd.DataFrame(
            {"original_feature": original, "resolved_symbol": names, "mapped": original != names}
        ).to_csv(OUT / (s["GSM"] + "_gene_mapping.tsv"), sep="\t", index=False)
        bcs = pd.read_csv(barcode, sep="\t", header=None)[0].astype(str).to_numpy()
        mat, umi, genes, pct = summarize(mat, names)
        kept = np.flatnonzero(umi >= 100)
        ambient = np.asarray(mat[:, (umi > 0) & (umi <= 100)].sum(axis=1)).ravel()
        info = {
            "raw_barcodes": mat.shape[1],
            "nonzero_barcodes": int((umi > 0).sum()),
            "umi_lt100": int((umi < 100).sum()),
            "feature_types": {"Gene Expression": mat.shape[0]},
        }
        mat = mat[:, kept]
        bcs = bcs[kept]
        umi = umi[kept]
        genes = genes[kept]
        pct = pct[kept]
    # Sum duplicate symbols before counting detected genes or matching reference features.
    unique, inv = np.unique(names, return_inverse=True)
    agg = sparse.csr_matrix(
        (np.ones(len(names), dtype=np.int32), (inv, np.arange(len(names)))),
        shape=(len(unique), len(names)),
    )
    mat = (agg @ mat).tocsc()
    ambient = np.asarray(agg @ ambient).ravel()
    names = unique
    mat, umi, genes, pct = summarize(mat, names)
    return mat, names, np.asarray(bcs), kept, umi, genes, pct, ambient, info


if __name__ == "__main__":
    samples = json.loads((ROOT / "sample_manifest.json").read_text())
    summary = []
    for s in samples:
        st = time.time()
        gsm = s["GSM"]
        dest = OUT / gsm
        dest.mkdir(exist_ok=True)
        if (dest / "summary.json").exists():
            row = json.loads((dest / "summary.json").read_text())
            summary.append(row)
            print("cached", gsm, flush=True)
            continue
        mat, names, bcs, raw_ix, umi, genes, pct, ambient, info = read_sample(s)
        reason = np.full(len(bcs), "pass", dtype=object)
        reason[umi < 300] = "low_umi"
        reason[(reason == "pass") & (genes < 200)] = "low_genes"
        reason[(reason == "pass") & (pct > 20)] = "high_mito"
        frame = pd.DataFrame(
            {
                "barcode": bcs,
                "raw_column_index": raw_ix,
                "umi": umi,
                "detected_genes": genes,
                "mt_pct": pct,
                "frozen_qc_pass": reason == "pass",
                "frozen_qc_reason": reason,
            }
        )
        frame.to_csv(dest / "cells.tsv.gz", sep="\t", index=False)
        sparse.save_npz(dest / "counts.npz", mat)
        pd.DataFrame({"gene": names, "ambient_counts": ambient}).to_csv(
            dest / "genes.tsv", sep="\t", index=False
        )
        row = {
            **s,
            **info,
            "candidate_barcodes_umi_ge100": len(bcs),
            "frozen_qc": int((reason == "pass").sum()),
            "qc_reasons_candidates": dict(pd.Series(reason).value_counts()),
            "median_umi_candidates": float(np.median(umi)),
            "median_genes_candidates": float(np.median(genes)),
            "genes": len(names),
            "nnz_candidates": mat.nnz,
            "seconds": round(time.time() - st, 2),
        }
        row = {k: int(v) if isinstance(v, np.integer) else v for k, v in row.items()}
        (dest / "summary.json").write_text(json.dumps(row, indent=2, default=int) + "\n")
        summary.append(row)
        (ROOT / "qc_survey.json").write_text(json.dumps(summary, indent=2, default=int) + "\n")
        print(
            gsm,
            s["title"],
            "candidates",
            len(bcs),
            "frozenQC",
            row["frozen_qc"],
            "seconds",
            row["seconds"],
            flush=True,
        )
        del mat
        gc.collect()
    pd.DataFrame(
        [{k: v for k, v in x.items() if not isinstance(v, (dict, list))} for x in summary]
    ).to_csv(ROOT / "qc_survey.tsv", sep="\t", index=False)
