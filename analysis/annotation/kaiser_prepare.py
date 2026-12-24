"""Recover published pre-HTO RNA screen from Zenodo count matrices, not a cell call."""

import re

import h5py
import numpy as np
import pandas as pd
from common import W, X, jwrite, write
from scipy import sparse

src = W.parent / "external/Kaiser_10402868"
labels = dict(
    re.findall(
        r'featVec\[featVec == "(sepsis[12]_HAB[0-9]+)"\] = "(control|sepsis)"',
        (src / "process.R").read_text(encoding="utf8"),
    )
)
assert len(labels) == 17
jwrite(X / "kaiser_tag_map.json", labels)
for k in [1, 2]:
    p = X / f"kaiser{k}"
    p.mkdir(exist_ok=True)
    if (p / "ready.json").exists():
        continue
    with h5py.File(src / f"sepsis{k}_raw_feature_bc_matrix.h5") as h:
        a = h["matrix"]
        features = a["features"]
        ns = features["name"].asstr()[:]
        kinds = features["feature_type"].asstr()[:]
        r = kinds == "Gene Expression"
        ab = kinds == "Antibody Capture"
        z = sparse.csc_matrix(
            (a["data"][:].astype(np.int32), a["indices"][:], a["indptr"][:]), shape=a["shape"][:]
        )
        z.sum_duplicates()
        z.eliminate_zeros()
        x = z[r]
        gs = ns[r]
        u = x.sum(0).A1
        ng = np.diff(x.indptr)
        mt = x[np.char.startswith(gs.astype(str), "MT-")].sum(0).A1
        sel = (ng > 100) & (ng < 6000) & (u > 100) & (100 * mt < 15 * u)
        assert sel.sum() == {1: 39790, 2: 36525}[k]
        keys = np.array(a["barcodes"][:][sel], str)
        assert len(np.unique(keys)) == len(keys)
        adt = pd.DataFrame(z[ab][:, sel].T.toarray(), columns=ns[ab])
        adt.insert(0, "barcode", keys)
        write(adt, p / "antibodies.tsv")
        aux = pd.DataFrame({"barcode": keys, "umi": u[sel], "mt": mt[sel], "genes": ng[sel]})
        write(aux, p / "qc.tsv")
        sparse.save_npz(p / "raw.npz", x[:, sel], compressed=False)
        (p / "genes.txt").write_text("\n".join(gs) + "\n")
        write(
            pd.DataFrame(dict(gene=gs, feature_id=features["id"].asstr()[:][r])),
            p / "feature_map.tsv",
        )
        jwrite(
            p / "ready.json",
            dict(
                lib=k,
                n=int(sum(sel)),
                n_genes=len(gs),
                duplicated=len(gs) - len(set(gs)),
                mt_genes=[g for g in gs if g.startswith("MT-")],
            ),
        )
        print(k, len(keys), len(gs) - len(set(gs)), flush=True)
        del x, z
