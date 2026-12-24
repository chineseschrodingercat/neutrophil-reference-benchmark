"""Frozen panels, common genes, matched feature refit, original fine labels and fixed-set thinning."""

import pickle

import anndata as ad
import celltypist
import numpy as np
import pandas as pd
from celltypist.models import Model
from paths import (
    ANNOTATION_DIR,
    CT,
    SEED,
    C,
    O,
    W,
    data,
    genes,
    hash_file,
    hvg,
    idx,
    markers,
    norm,
    rd,
    read,
    targets,
    write,
)
from scipy import sparse
from threadpoolctl import threadpool_limits

assert hash_file(W / "PROTOCOL.md") == read(W / "protocol.json")["sha256"]


def model_bank():
    models = {"Low": Model.load(str(CT["Low"])), "High": Model.load(str(CT["High"]))}
    with (ANNOTATION_DIR / "models/SinhaCT.pkl").open("rb") as f:
        models["Sinha"] = pickle.load(f)
    panel = sorted(
        set(hvg) & set(models["Low"].classifier.features) & set(models["High"].classifier.features)
    )
    assert len(panel) == 1593 and len(hvg) == 2000
    x, g, m = data("Training")
    assert (m.group.eq("Neutrophil") == m.subgroup.eq("Neutrophil")).all()
    write(m.groupby(["group", "subgroup"]).size().rename("n").reset_index(), O / "sinha_labels.tsv")
    for key, labels, feat in [("Sinha1593", m.group, panel), ("SinhaFine", m.subgroup, hvg)]:
        store = C / (key + ".pkl")
        if store.exists():
            with store.open("rb") as f:
                o = pickle.load(f)
        else:
            a = norm(x[:, idx(g, feat)], m.umi)
            o = celltypist.train(
                a,
                labels=labels.to_numpy(),
                genes=np.array(feat),
                check_expression=False,
                C=1.0,
                solver="lbfgs",
                max_iter=500,
                n_jobs=1,
                random_state=SEED,
                date="2026-12-24",
                source="Sinha 14330795 / 31562957",
                details="Reference and label sensitivity",
            )
            assert o.classifier.n_iter_.max() < 500
            with store.open("wb") as f:
                pickle.dump(o, f)
        assert set(o.classifier.classes_) == set(labels) and set(o.classifier.features) == set(feat)
        models[key] = o
        print(key, len(labels), len(set(labels)), len(feat), o.classifier.n_iter_.max(), flush=True)
    (O / "CT_intersection_genes.txt").write_text("\n".join(panel) + "\n")
    return models, panel


def sparse_input(p, pct, g, n):
    f = p / str(pct)
    s = read(f / "manifest.json")
    args = tuple(np.fromfile(f / i, dtype="<i4") for i in ["x", "i", "p"])
    x = sparse.csr_matrix(args, shape=(n, len(g)))
    assert x.has_canonical_format and x.sum() == s["total"]
    return x


def predict(model, x, umi, g, restrict, name, mode, query, tag, pct):
    clf = model.classifier
    scale = model.scaler
    ordered = np.array(clf.features)
    keep = np.flatnonzero(
        np.isin(ordered, list(set(g) & (set(restrict) if restrict is not None else set(g))))
    )
    sub = ordered[keep]
    ii = idx(g, sub)
    assert len(sub) == len(set(sub))
    classes = np.array(clf.classes_)
    target = np.isin(classes, targets)
    assert target.any()
    mean = scale.mean_[keep] if scale.with_mean else np.zeros(len(keep))
    sd = scale.scale_[keep]
    base = -mean / sd
    weights = clf.coef_[:, keep]
    offset = base @ weights.T + clf.intercept_
    m = np.flatnonzero(np.isin(classes, ["Classical monocytes", "Monocytes", "Mono", "CD14 Mono"]))
    assert len(m)
    ref_t = {"Low": "Neutrophils", "High": "Granulocytes"}.get(name, "Neutrophil")
    ref_m = {"Low": "Classical monocytes", "High": "Monocytes", "SinhaFine": "CD14 Mono"}.get(
        name, "Mono"
    )
    ti = list(classes).index(ref_t)
    mi = list(classes).index(ref_m)
    paired = weights[ti] - weights[mi]
    out = []
    contri = np.zeros(len(keep))
    paired_sum = 0
    num = 0
    active_sum = 0
    primary_positive = query.reference.eq("positive").to_numpy()
    for start in range(0, len(umi), 4096):
        sel = slice(start, min(start + 4096, len(umi)))
        xx = norm(x[sel][:, ii], umi[sel])
        nz = np.diff(xx.indptr) > 0
        xx.data = np.minimum((xx.data - mean[xx.indices]) / sd[xx.indices], 10) - base[xx.indices]
        z = np.asarray(xx @ weights.T) + offset
        best = z.argmax(1)
        score = z[np.arange(len(best)), best]
        major = classes[best].astype(object)
        # For frozen models preserve the native prediction convention, even after thinning.
        missing = umi[sel] == 0 if name in ["Low", "High"] and mode == "native" else ~nz
        major[missing] = "no_signal"
        out.append(
            pd.DataFrame(
                dict(
                    label=major,
                    call=np.isin(major, targets),
                    rejected=missing,
                    top_decision=score,
                    best_target=z[:, target].max(1),
                    best_monocyte=z[:, m].max(1),
                    margin=z[:, target].max(1) - z[:, ~target].max(1),
                    target_minus_mono=z[:, ti] - z[:, mi],
                    features_detected=np.diff(xx.indptr),
                )
            )
        )
        positive = primary_positive[sel]
        if positive.any():
            n = positive.sum()
            delta = np.asarray(xx[positive].sum(0)).ravel()
            contrib = (delta + n * base) * paired
            active_sum += delta @ paired
            contri += contrib
            paired_sum += (z[positive, ti] - z[positive, mi]).sum()
            num += n
        if start == 0 and mode == "native" and pct == 100:
            win = norm(x[:64], umi[:64])
            a = ad.AnnData(win, var=pd.DataFrame(index=g))
            pred = celltypist.annotate(a, model=model, majority_voting=False)
            observed = pred.decision_matrix.loc[:, classes].to_numpy()
            assert np.allclose(z[:64], observed, atol=1e-7, rtol=1e-7), (
                name,
                np.max(abs(z[:64] - observed)),
            )
    y = pd.concat(out, ignore_index=True)
    assert len(y) == len(query)
    if tag == "Kwok" and pct == 100:
        intercept = clf.intercept_[ti] - clf.intercept_[mi]
        assert np.isclose(contri.sum() + num * intercept, paired_sum)
        c = pd.DataFrame(
            dict(
                gene=sub,
                target_weight=weights[ti],
                monocyte_weight=weights[mi],
                centered_contribution=contri / num,
                nonzero_contribution=contri / num - base * paired,
            )
        )
        c["panel_M4"] = c.gene.isin(markers)
        c["target"] = ref_t
        c["competitor"] = ref_m
        if mode == "native":
            write(c.sort_values("centered_contribution"), O / ("Kwok_logit_" + name + ".tsv.gz"))
        logit_rows.append(
            dict(
                model=name,
                mode=mode,
                target=ref_t,
                competitor=ref_m,
                n=num,
                nonzero_mean=active_sum / num,
                absent_baseline=float(base @ paired),
                intercept=intercept,
                mean_margin=paired_sum / num,
                net_centered=contri.sum() / num,
            )
        )
    key = name + ("_restricted" if restrict is not None else "")
    if mode == "native" and pct == 100 and name in ["Low", "High", "Sinha"]:
        field = "CTref_label" if name == "Sinha" else "CellTypist_" + name + "_label"
        assert (y.label == query[field]).all(), (name, tag, (y.label != query[field]).sum())
    result = y[
        ["label", "call", "rejected", "margin", "target_minus_mono", "features_detected"]
    ].copy()
    result.insert(0, "id", query.id)
    write(result, C / tag / f"CT_{key}_{pct}.tsv.gz")
    row = dict(
        dataset=tag,
        model=key,
        depth=pct,
        n_features=len(sub),
        nominal_features=len(ordered),
        classes=len(classes),
        target_classes=",".join(classes[target]),
        markers_included=",".join(sorted(set(sub) & set(markers))),
    )
    for outcome in ["positive", "negative", "unknown"]:
        a = y[query.reference == outcome]
        if not len(a):
            continue
        summary.append(
            dict(
                **row,
                reference=outcome,
                n=len(a),
                called=int(a.call.sum()),
                rejected=int(a.rejected.sum()),
                no_target_winner=int((a.margin < 0).sum()),
                median_detected=float(a.features_detected.median()),
                median_target_margin=float(a.margin.median()),
                mean_target_margin=float(a.margin.mean()),
                median_target_minus_mono=float(a.target_minus_mono.median()),
                n_mono_higher=int((a.best_monocyte > a.best_target).sum()),
                score_ge_0=int((a.best_target >= 0).sum()),
            )
        )
        for label, n in a.label.value_counts().items():
            destinations.append(
                dict(
                    dataset=tag, model=key, depth=pct, reference=outcome, destination=label, cells=n
                )
            )
    print(tag, pct, key, len(sub), y.call.sum(), flush=True)


def run():
    bank, panel = model_bank()
    for tag in ["Abc", "Plaque", "Kwok"]:
        p = C / tag
        g = genes(p)
        q = rd(p / "labels.tsv.gz")
        query = q[q.primary].reset_index(drop=True)
        assert query.id.equals(rd(p / "query.tsv").id)
        for pct in [100] if tag == "Plaque" else [100, 50, 25]:
            x = sparse_input(p, pct, g, len(query))
            umi = x.sum(1).A1
            if pct == 100:
                assert np.array_equal(query.umi, umi)
            for key, model in bank.items():
                if pct != 100 and key not in ["Low", "High", "Sinha"]:
                    continue
                predict(model, x, umi, g, None, key, "native", query, tag, pct)
                if pct == 100 and key in ["Low", "High", "Sinha"]:
                    predict(model, x, umi, g, panel, key, "restricted", query, tag, pct)
            del x
        write(pd.DataFrame(summary), O / "CellTypist_controls.tsv")
        write(pd.DataFrame(destinations), O / "CellTypist_destinations.tsv")
    write(pd.DataFrame(logit_rows), O / "Kwok_logit_components.tsv")
    print("PASS", len(summary), len(destinations))


if __name__ == "__main__":
    logit_rows = []
    summary = []
    destinations = []
    with threadpool_limits(limits=2):
        run()
