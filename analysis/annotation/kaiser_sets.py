"""Keep the two public libraries separate; never merge stroke or infer donor from RNA."""

import json
import sys

import numpy as np
import pandas as pd
from common import D, X, rd, save_data
from scipy import sparse


def create(k, mode):
    a = X / f"kaiser{k}"
    lab = json.loads((X / "kaiser_tag_map.json").read_text())
    f = rd(a / "antibodies.tsv").set_index("barcode")
    q = rd(a / "qc.tsv").set_index("barcode")
    dem = rd(a / "demux.tsv").set_index("barcode")
    assert f.index.is_unique and f.index.equals(q.index) and f.index.equals(dem.index)
    if mode == "Recon":
        elig = dem.loc[dem["class"] == "Singlet"].copy()
        elig["sample"] = "sepsis" + str(k) + "_" + elig["tag"].astype(str)
    elif mode == "Author":
        elig = rd(a / "author_map.tsv").set_index("barcode")
        assert elig.index.is_unique and elig.index.isin(q.index).all()
    else:
        raise ValueError(mode)
    keys = elig.index
    assert elig["sample"].isin(lab).all()
    pos = q.index.get_indexer(keys)
    assert (pos >= 0).all()
    x = sparse.load_npz(a / "raw.npz")[:, pos].tocsc()
    gs = (a / "genes.txt").read_text().splitlines()
    s = elig["sample"]
    m = pd.DataFrame(
        {
            "barcode": keys.to_numpy(),
            "sample": s.to_numpy(),
            "subject": s.to_numpy(),
            "group": s.map(lab).to_numpy(),
            "batch": "sepsis" + str(k),
            "hto_demux": dem.loc[keys, "class"].to_numpy(),
        }
    )
    g = f.loc[keys, [key for key in f if not key.startswith("HAB")]]
    assert g.shape[1] == 10
    tag = "Kaiser" + mode + str(k)
    m = save_data(tag, x, gs, m, g)
    assert np.array_equal(m.umi, q.loc[keys, "umi"])
    assert np.array_equal(m.mt_counts, q.loc[keys, "mt"])
    print(
        tag,
        len(m),
        m["sample"].nunique(),
        "gene_count_after_collapse_diff",
        int((m.n_genes.to_numpy() != q.loc[keys, "genes"].to_numpy()).sum()),
    )


for mode in sys.argv[1:]:
    for k in (1, 2):
        if not (D / ("Kaiser" + mode + str(k)) / "ready.json").exists():
            create(k, mode)
