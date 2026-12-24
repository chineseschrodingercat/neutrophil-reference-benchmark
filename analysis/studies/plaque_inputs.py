"""Rebuild the six ADT tables from the selected public GSE253904 files only."""

import gzip
from pathlib import Path

import pandas as pd
from scipy.io import mmread

P = Path(__file__).resolve().parent
src = P / "atherosclerosis"
out = P / "audit"


def one(pattern):
    vals = list(src.glob(pattern))
    if len(vals) != 1:
        raise ValueError(f"Expected exactly one file for {pattern}. Found {len(vals)}.")
    return vals[0]


def run():
    inventory = pd.read_csv(out / "atherosclerosis_sample_inventory.tsv", sep="\t")
    use = inventory.loc[inventory.ADT_features.gt(0)]
    assert len(use) == 6 and use.gsm.is_unique and use.cells.sum() == 26226
    for row in use.itertuples():
        s = row.gsm
        fields = pd.read_csv(one(s + "*features*"), sep="\t", header=None)
        raw = gzip.decompress(one(s + "*barcodes*").read_bytes()).decode("utf8").splitlines()
        mat = mmread(one(s + "*matrix*")).tocsr()
        assert (
            mat.shape == (len(fields), len(raw))
            and len(raw) == row.cells
            and len(set(raw)) == len(raw)
        )
        protein = (fields[2] == "Antibody Capture").to_numpy()
        rna = (fields[2] == "Gene Expression").to_numpy()
        assert int(mat[protein].sum()) == row.ADT_sum and int(mat[rna].sum()) == row.RNA_sum
        assert protein.sum() == row.ADT_features and rna.sum() == row.RNA_features
        z = pd.DataFrame(mat[protein].T.toarray(), index=raw, columns=fields.loc[protein, 0])
        assert z.columns.is_unique and sum(v.startswith("IsoCtrl") for v in z) == 9
        assert all(
            marker in z
            for marker in [
                "CD66b",
                "CD15",
                "CD16",
                "CD193",
                "CD3",
                "CD19",
                "CD56",
                "CD14",
                "HLA-DR",
            ]
        )
        z.to_csv(
            out / (s + "_ADT_counts.tsv.gz"), sep="\t", compression={"method": "gzip", "mtime": 0}
        )
        print(s, len(z), int(z.to_numpy().sum()), flush=True)


if __name__ == "__main__":
    run()
