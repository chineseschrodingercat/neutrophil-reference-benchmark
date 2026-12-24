import sys

from common import data_dirs, mtx_bin, rd, write
from scipy import sparse

for tag in sys.argv[1:]:
    for p in data_dirs([tag]):
        if (p / "r.meta.tsv").exists():
            continue
        d = rd(p / "meta.tsv.gz")
        x = sparse.load_npz(p / "rna.npz")
        mtx_bin(p / "mtx", x)
        keys = ["id", "sample", "umi", "source", "primary", "alt"]
        if p.name == "Training":
            keys += ["group"]
        write(d[keys], p / "r.meta.tsv")
        print("READY", p.name, flush=True)
