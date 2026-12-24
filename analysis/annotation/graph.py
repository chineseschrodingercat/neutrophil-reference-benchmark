"""RNA-only 15-neighbour graph per cohort/platform. Saves original ordered cell identifiers."""

import sys
from datetime import datetime

import faiss
import igraph as ig
import leidenalg
import numpy as np
import pandas as pd
from common import X, data_dirs, genes, rd, rowindex, seed, write
from scipy import sparse
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

faiss.omp_set_num_threads(1)


def run(p):
    if (p / "clusters.tsv.gz").exists():
        return
    x = sparse.load_npz(p / "rna.npz")
    m = rd(p / "meta.tsv.gz")
    g = genes(p)
    h = (X / "hvgs.txt").read_text().splitlines()
    a = x[rowindex(g, h)].T.tocsr().astype(np.float32)
    nz = np.diff(a.indptr) > 0
    a = a[nz].multiply((1e4 / m.umi[nz].to_numpy())[:, None]).tocsr()
    np.log1p(a.data, out=a.data)
    a = StandardScaler(with_mean=False).fit_transform(a)
    print("PCA", p.name, a.shape, datetime.now(), flush=True)
    pcs = PCA(n_components=30, svd_solver="arpack", random_state=seed).fit_transform(a)
    mat = np.ascontiguousarray(pcs, dtype="float32")
    print("NN", p.name, datetime.now(), flush=True)
    index = faiss.IndexHNSWFlat(30, 20)
    index.hnsw.efConstruction = 60
    index.hnsw.efSearch = 48
    index.add(mat)
    dst, neighbors = index.search(mat, 16)
    weights = np.exp(-dst / np.maximum(dst[:, -1:], 1e-9))
    w = sparse.csr_matrix(
        (weights.flatten(), (np.repeat(np.arange(len(mat)), 16), neighbors.flatten())),
        shape=(len(mat), len(mat)),
    )
    w.setdiag(0)
    w.eliminate_zeros()
    w = w.maximum(w.T)
    ed = sparse.triu(w, k=1).tocoo()
    graph = ig.Graph(n=w.shape[0], edges=np.column_stack((ed.row, ed.col)), directed=False)
    print("LEIDEN", p.name, len(ed.data), datetime.now(), flush=True)
    cl = leidenalg.find_partition(
        graph,
        leidenalg.RBConfigurationVertexPartition,
        weights=ed.data.astype(float),
        resolution_parameter=0.5,
        n_iterations=2,
        seed=seed,
    )
    d = pd.DataFrame(dict(id=m.id, cluster=-1))
    d.loc[nz, "cluster"] = cl.membership
    write(d, p / "clusters.tsv.gz")
    print("DONE", p.name, len(d), len(cl), datetime.now(), flush=True)


if __name__ == "__main__":
    for tag in sys.argv[1:]:
        for path in data_dirs([tag]):
            run(path)
