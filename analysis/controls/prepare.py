"""Read the preserved files. Generate one matched thinning for both classification families."""

import sys

import numpy as np
import pandas as pd
from paths import (
    BENCHMARK_DIR,
    SEED,
    C,
    W,
    data,
    hash_file,
    load_calls,
    rd,
    read,
    save,
    write,
)

assert hash_file(W / "PROTOCOL.md") == read(W / "protocol.json")["sha256"]


def prep(tag):
    p = C / tag
    p.mkdir(exist_ok=True)
    x, g, m = data(tag)
    a = load_calls(tag, m)
    flag = m.primary.to_numpy()
    if tag == "Abc":
        files = []
        for s in a["sample"].unique():
            f = BENCHMARK_DIR / "R_results" / ("abc__" + s) / "scDblFinder.tsv.gz"
            if f.exists():
                files.append(rd(f))
        a = a.merge(pd.concat(files), on="barcode", how="left", validate="one_to_one", sort=False)
        assert a.id.equals(m.id)
    assert a.id.equals(m.id)
    write(a, p / "labels.tsv.gz")
    d = a.loc[
        flag, ["id", "sample", "reference", "umi", "subject", "barcode", "n_genes"]
    ].reset_index(drop=True)
    write(d, p / "query.tsv")
    (p / "genes.txt").write_text("\n".join(g) + "\n", encoding="utf8")
    x = x[flag].tocsr()
    for pct in [100, 50, 25] if tag in ["Kwok", "Abc"] else [100]:
        if pct == 100:
            z = x
        else:
            rng = np.random.default_rng(SEED + pct)
            z = x.copy()
            z.data = rng.binomial(z.data, pct / 100).astype(np.int32)
            z.eliminate_zeros()
        f = p / str(pct)
        f.mkdir(exist_ok=True)
        for k, t in [("i", z.indices), ("p", z.indptr), ("x", z.data)]:
            t.astype("<i4", copy=False).tofile(f / k)
        save(
            f / "manifest.json",
            dict(
                n=z.shape[0],
                features=z.shape[1],
                nonzero=int(z.nnz),
                total=int(z.sum()),
                zero_rows=int((np.diff(z.indptr) == 0).sum()),
                hashes={k: hash_file(f / k) for k in ["x", "i", "p"]},
            ),
        )
        print(tag, pct, z.shape, z.nnz, int(z.sum()), flush=True)


if __name__ == "__main__":
    for tag in sys.argv[1:] or ["Abc", "Kwok", "Plaque"]:
        prep(tag)
