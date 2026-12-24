import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from common import D, X, genes, rowindex
from scipy import sparse


def run():
    p = D / "Training"
    g = genes(p)
    ids = (X / "shared_genes.txt").read_text().splitlines()
    ii = rowindex(g, ids)
    x = sparse.load_npz(p / "rna.npz")[ii, :].T.tocsr().astype(np.float32)
    a = ad.AnnData(x, var=pd.DataFrame(index=ids))
    sc.pp.highly_variable_genes(a, n_top_genes=2000, flavor="seurat_v3", span=0.3)
    from resolve_features import resolve

    use = resolve(a)
    print(
        "HVG",
        len(use),
        "Neut-marker coverage",
        sorted(
            set(use)
            & set("CXCR1 CXCR2 FCGR3B S100A8 S100A9 MPO CSF3R LTF MMP9 CEACAM8 CSF3R FPR1".split())
        ),
    )


if __name__ == "__main__":
    run()
