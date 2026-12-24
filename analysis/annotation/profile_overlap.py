"""Check exact, symbol-matched RNA count profiles across train and evaluation partitions."""

import hashlib

import numpy as np
import pandas as pd
from common import D, O, X, data_dirs, genes, rowindex, write
from scipy import sparse

panel = (X / "shared_genes.txt").read_text().splitlines()
assert len(panel) == len(set(panel)) == 12842


def profiles(p):
    x = sparse.load_npz(p / "rna.npz")
    y = x[rowindex(genes(p), panel)].tocsc()
    y.sum_duplicates()
    y.sort_indices()
    y.eliminate_zeros()
    assert y.has_canonical_format and y.data.dtype.kind in "iu" and y.data.min() > 0
    idx = y.indices.astype("<i4", copy=False)
    v = y.data.astype("<i4", copy=False)
    n = np.diff(y.indptr)
    for i, (a, b) in enumerate(zip(y.indptr[:-1], y.indptr[1:])):
        if a == b:
            yield 0, None
        else:
            h = hashlib.sha256(idx[a:b].tobytes())
            h.update(v[a:b].tobytes())
            yield int(n[i]), h.digest()


train = dict()
for n, h in profiles(D / "Training"):
    if n:
        train[h] = n
rows = []
for p in data_dirs(["KaiserRecon", "Liu", "Hatje", "Kwok", "Abc", "Plaque"]):
    cells = empty = overlap = supported = matched = 0
    for n, h in profiles(p):
        cells += 1
        empty += n == 0
        supported += n >= 100
        if h and h in train:
            assert train[h] == n
            overlap += 1
            matched += n >= 100
    rows.append(
        dict(
            partition=p.name,
            features=len(panel),
            training_distinct_nonempty=len(train),
            cells=cells,
            empty=empty,
            exact_match_nonempty=overlap,
            at_least_100_features=supported,
            exact_match_with_100plus=matched,
        )
    )
    print(p.name, cells, empty, overlap, matched, flush=True)
z = pd.DataFrame(rows)
assert z.cells.sum() == 907870 and len(z) == 12
write(z, O / "training_profile_overlap.tsv")
