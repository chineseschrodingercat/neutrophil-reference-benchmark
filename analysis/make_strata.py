"""Compact, count-preserving signatures for an independent summary replay.
Reads frozen source-level classifications. The derived table has no expression profiles or barcode keys."""

import json
import os
import sys
from pathlib import Path

B = Path(__file__).resolve().parent
ROOT = B
W = ROOT / "annotation"
os.environ.update(OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
sys.path.insert(0, str(W))
import numpy as np
import pandas as pd
from evaluate import H, checked, data_dirs, predictions, rd, refs, write

out = B / "derived"
out.mkdir(exist_ok=True, parents=True)
frames = []
index = []
for ds in ["Kwok", "Plaque", "Abc", "Hatje", "KaiserRecon", "Liu"]:
    for folder in data_dirs([ds]):
        print("partition", folder.name, flush=True)
        m = rd(folder / "meta.tsv.gz")
        assert m.id.is_unique and not m.duplicated(["sample", "barcode"]).any()
        for name, digest in json.loads((folder / "ready.json").read_text())["files"].items():
            assert H(folder / name) == digest
        external = ds in ("KaiserRecon", "Liu")
        y, r = predictions(folder, m, external)
        gates, side, st = refs(folder, m, external)
        ct = checked(folder, "CTref", m.id)
        y["CTref"] = ct.call.to_numpy(dtype=bool)
        r["CTref"] = ct.rejected.to_numpy(dtype=bool)
        unit = pd.DataFrame(dict(cohort=ds, sample=m["sample"], analysis=m.analysis.astype("int8")))
        ori = "flow" if ds == "Hatje" else "primary"
        unit["reference"] = gates[ori]
        unit["supplemental"] = (
            gates["pooled99"] if ds == "KaiserRecon" else gates["dualTB"] if ds == "Liu" else "none"
        )
        unit["sort"] = st if st is not None else "-"
        mm = m.mt_counts.to_numpy(dtype="int64") * 100
        u = m.umi.to_numpy(dtype="int64")
        g = m.n_genes.to_numpy(dtype="int64")
        # Each comparison operates on integer molecule counts. No MT fraction is reconstructed for ABC.
        unit["mt_first_cap"] = np.select(
            [mm <= v * u for v in (5, 10, 15, 20, 25)], [5, 10, 15, 20, 25], default=99
        )
        unit["mt_lt10"] = (mm < 10 * u).astype("int8")
        unit["umi_floor"] = np.select([u >= k for k in [500, 300, 100]], [500, 300, 100], default=0)
        unit["gene_floor"] = np.select(
            [g >= k for k in [300, 200, 100]], [300, 200, 100], default=0
        )
        unit["gene_ceiling"] = np.select([g <= k for k in [2500, 5000]], [2500, 5000], default=9999)
        primary = (unit.umi_floor >= 300) & (unit.gene_floor >= 200) & (unit.mt_first_cap <= 20)
        alt = (unit.gene_floor >= 100) & (unit.gene_ceiling <= 2500) & (unit.mt_lt10 == 1)
        assert (m.primary == primary).all() and (m.alt == alt).all()
        for k in [
            "M4",
            "CTLow",
            "CTHigh",
            "SingleR_raw",
            "SingleR_fixed",
            "SR_primary",
            "SR_alt",
            "Seurat",
            "scANVI",
            "ScType",
            "SCN",
            "CTref",
        ]:
            assert not (y[k] & r[k]).any()
            unit[k] = y[k].astype("int8") - r[k].astype("int8")
            if k in ["SR_primary", "SR_alt"]:
                unit.loc[~m[k[3:]], k] = -2
        if ds == "Abc":
            assert (mm == 0).all()
            # Both eligibility fields above reduce to the UMI and gene criteria in these data.
            unit["mt_first_cap"] = 0
            unit["mt_lt10"] = -1
        grp = (
            unit.groupby(list(unit.columns), dropna=False, sort=True)
            .size()
            .reset_index(name="count")
        )
        assert grp["count"].sum() == len(m)
        for name, z in m.groupby("sample"):
            assert z.subject.nunique() == 1
            index.append(
                dict(
                    cohort=ds,
                    partition=folder.name,
                    sample=name,
                    unit=z.subject.iloc[0],
                    input_cells=len(z),
                    analysis_cells=int(z.analysis.sum()),
                )
            )
        frames.append(grp)
        print("  full", len(m), "analysis", m.analysis.sum(), "distinct", len(grp))
        del m, y, r, ct, gates, side, st, unit, grp
x = pd.concat(frames, ignore_index=True)
assert x["count"].sum() == 907870 and len(index) == 192
write(x, out / "strata.tsv.gz")
write(pd.DataFrame(index), out / "units.tsv")
print(x.shape, "input records", x["count"].sum(), (out / "strata.tsv.gz").stat().st_size)
