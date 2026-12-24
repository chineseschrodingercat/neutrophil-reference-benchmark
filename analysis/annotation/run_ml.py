import importlib.metadata as im
import pickle
import random
import sys
from datetime import datetime, timezone

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import torch
from common import D, W, X, data_dirs, genes, rd, rowindex, save_preds, seed
from scipy import sparse

torch.set_num_threads(2)
torch.set_num_interop_threads(1)
torch.set_float32_matmul_precision("highest")
random.seed(seed)
np.random.seed(seed)
torch.manual_seed(seed)
features = (X / "hvgs.txt").read_text().splitlines()


def make(p, reference=False):
    x = sparse.load_npz(p / "rna.npz")
    m = rd(p / "meta.tsv.gz")
    ii = rowindex(genes(p), features)
    xx = x[ii].T.tocsr().astype("float32")
    assert np.isfinite(xx.data).all()
    obs = pd.DataFrame(index=m.id)
    obs["labels"] = m["group"].astype(str).to_numpy() if reference else "Unassigned"
    obs["batch"] = ("Sinha_" + m["sample"].astype(str)).to_numpy() if reference else p.name
    for k in ("batch", "labels"):
        obs[k] = obs[k].astype("category")
    a = ad.AnnData(xx, obs=obs, var=pd.DataFrame(index=features))
    a.var["highly_variable"] = True
    print(p.name, a.shape, "no HVG signal", qty(xx.indptr), flush=True)
    return a


def qty(ip):
    return int((np.diff(ip) == 0).sum())


def normalize(a):
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)


def report(p, k, label, scores, nz):
    labels = np.array(label, dtype=object)
    rej = (labels == "rand") | ~nz
    d = pd.DataFrame(
        dict(
            id=rd(p / "meta.tsv.gz", usecols=["id"]).id,
            label=labels,
            score=np.max(scores.to_numpy(), axis=1),
            neut_score=scores["Neutrophil"].to_numpy(),
            no_signal=~nz,
            rejected=rej,
            call=(labels == "Neutrophil") & ~rej,
        )
    )
    assert np.isfinite(d.score[nz]).all() and (d.score[nz] <= 1.00001).all()
    d.loc[~nz, "label"] = "no_signal"
    save_preds(p, k, d)
    print(
        "DONE",
        k,
        p.name,
        len(d),
        "calls",
        int(d.call.sum()),
        "rejected",
        int(rej.sum()),
        flush=True,
    )


def scn(paths):
    import pySingleCellNet as net

    model = W / "models" / "singlecellnet.pkl"
    if model.exists():
        with model.open("rb") as fp:
            mod = pickle.load(fp)
    else:
        a = make(D / "Training", True)
        normalize(a)
        print("Training official PySingleCellNet", flush=True)
        mod = net.tl.train_classifier(
            a, groupby="labels", n_top_genes=30, n_top_gene_pairs=40, n_trees=500, n_comps=30
        )
        print("Trained", mod.keys(), mod["classifier"].classes_, len(mod["topPairs"]), flush=True)
        assert "Neutrophil" in mod["classifier"].classes_
        with model.open("wb") as fp:
            pickle.dump(mod, fp)
    mod["classifier"].n_jobs = 2
    for p in paths:
        if (p / "SCN.tsv.gz").exists():
            continue
        d = make(p)
        normalize(d)
        scores = []
        labels = []
        for i in range(0, len(d), 8192):
            t = d[i : i + 8192].copy()
            net.tl.classify_anndata(t, mod, nrand=0)
            s = t.obsm["SCN_score"]
            assert isinstance(s, pd.DataFrame) and np.array_equal(s.index, t.obs_names)
            scores.append(s)
            labels.extend(t.obs["SCN_class_argmax"].tolist())
        score = pd.concat(scores)
        assert np.array_equal(score.index, d.obs_names)
        report(p, "SCN", labels, score, np.diff(d.X.indptr) > 0)


def sanvi(paths):
    import scvi

    scvi.settings.seed = seed
    scvi.settings.dl_num_workers = 0
    if torch.cuda.is_available():
        torch.cuda.set_per_process_memory_fraction(0.29)
    acc = "gpu" if torch.cuda.is_available() else "cpu"
    print("Start scANVI", im.version("scvi-tools"), acc, flush=True)
    model = W / "models/scanvi"
    opts = dict(
        batch_size=512,
        accelerator=acc,
        devices=1,
        enable_progress_bar=False,
        enable_model_summary=False,
        logger=False,
        enable_checkpointing=False,
        train_size=0.95,
        check_val_every_n_epoch=5,
    )
    if not (model / "model.pt").exists():
        a = make(D / "Training", True)
        scvi.model.SCVI.setup_anndata(a, batch_key="batch")
        vae = scvi.model.SCVI(
            a,
            n_layers=2,
            n_latent=20,
            gene_likelihood="nb",
            use_layer_norm="both",
            use_batch_norm="none",
            encode_covariates=True,
        )
        vae.train(max_epochs=30, **opts)
        m = scvi.model.SCANVI.from_scvi_model(
            vae, unlabeled_category="Unassigned", labels_key="labels"
        )
        m.train(max_epochs=20, **opts)
        m.save(str(model), overwrite=False, save_anndata=False)
        print("Trained SCANVI", m.summary_string, flush=True)
    for p in paths:
        if (p / "scANVI.tsv.gz").is_file():
            continue
        scvi.settings.seed = seed
        d = make(p)
        query = scvi.model.SCANVI.load_query_data(
            d, str(model), freeze_dropout=True, freeze_classifier=True, accelerator=acc
        )
        print("Loaded query", p.name, flush=True)
        query.train(
            max_epochs=10,
            plan_kwargs={"weight_decay": 0.0},
            **{**opts, "train_size": 1.0, "limit_val_batches": 0, "check_val_every_n_epoch": None},
        )
        scores = query.predict(soft=True, batch_size=512)
        assert np.array_equal(scores.index, d.obs_names)
        report(p, "scANVI", scores.idxmax(axis=1), scores, np.diff(d.X.indptr) > 0)
        del query, d, scores
        import gc

        gc.collect()
        if torch.cuda.is_available():
            torch.cuda.empty_cache()


if __name__ == "__main__":
    paths = list(dict.fromkeys(p for arg in sys.argv[2:] for p in data_dirs([arg])))
    assert paths
    print("Runs", sys.argv, datetime.now(timezone.utc).isoformat(), flush=True)
    {"scn": scn, "scanvi": sanvi}[sys.argv[1]](paths)
