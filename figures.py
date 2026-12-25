import hashlib
import json
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import os
import shutil

import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.patches import (
    Patch,
)

REPO = Path(__file__).resolve().parent
P = Path(os.environ.get("BENCHMARK_OUTPUT", str(REPO / "results"))).resolve()
P.mkdir(parents=True, exist_ok=True)
S = REPO / "figure_inputs/sources"
F = P / "figures"
O = P / "source_data"
O.mkdir(parents=True, exist_ok=True)
shutil.copy2(REPO / "figure_inputs/statistical_annotations.tsv", O / "statistical_annotations.tsv")
for f in [F, O, P / "audit"]:
    f.mkdir(exist_ok=True)
try:
    ARIAL = font_manager.findfont(
        font_manager.FontProperties(family="Arial"), fallback_to_default=False
    )
    FONT_FAMILY = "Arial"
except ValueError:
    ARIAL = font_manager.findfont(font_manager.FontProperties(family="DejaVu Sans"))
    FONT_FAMILY = "DejaVu Sans"
plt.rcParams.update(
    {
        "font.family": FONT_FAMILY,
        "font.size": 9,
        "font.weight": "bold",
        "axes.labelweight": "bold",
        "axes.titleweight": "bold",
        "axes.labelsize": 9.2,
        "axes.titlesize": 10,
        "axes.linewidth": 1.0,
        "xtick.labelsize": 8.3,
        "ytick.labelsize": 8.3,
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
        "xtick.major.pad": 3,
        "ytick.major.pad": 3,
        "xtick.major.size": 3.5,
        "ytick.major.size": 3.5,
        "axes.grid": False,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "svg.hashsalt": "cell-composition",
    }
)
M = ["CellTypist_Low", "CellTypist_High", "M4_anchor", "SingleR_pruned"]
LABEL = {
    "CellTypist_Low": "CT Low",
    "CellTypist_High": "CT High",
    "M4_anchor": "M4",
    "SingleR_pruned": "SingleR",
    "SingleR_raw": "SingleR unpruned",
    "Author_annotation": "Source labels",
}
C = {
    "CellTypist_Low": "#2271B2",
    "CellTypist_High": "#7854A8",
    "M4_anchor": "#D55E00",
    "SingleR_pruned": "#008A6C",
    "Author_annotation": "#505050",
}
MK = {
    "CellTypist_Low": "o",
    "CellTypist_High": "s",
    "M4_anchor": "^",
    "SingleR_pruned": "D",
    "Author_annotation": "x",
}
PC = {"positive": "#008A6C", "negative": "#2271B2", "unknown": "#B9BEC3"}
BC = {"same": "#008A6C", "cross": "#687580"}
# Only categorical x jitter is random. All measured y values and count data are unaltered.
RNG = np.random.default_rng(190919)
AUDIT = []
PANELS = []
STATS = pd.read_csv(O / "statistical_annotations.tsv", sep="\t").set_index("test_id")


def significance(ax, x1, x2, y, height, test_id):
    """Draw the paired comparison using the adjusted P value in the statistics table."""
    result = STATS.loc[test_id]
    (bracket,) = ax.plot(
        [x1, x1, x2, x2], [y - height, y, y, y - height], c="#20252A", lw=0.9, clip_on=True
    )
    symbol = ax.text(
        (x1 + x2) / 2,
        y + height * 0.16,
        result.annotation,
        ha="center",
        va="bottom",
        fontsize=10.2,
        weight="bold",
    )
    if not hasattr(ax, "_stat_tests"):
        ax._stat_tests = []
    ax._stat_tests.append(
        {"test_id": test_id, "p_Holm": float(result.p_Holm), "annotation": result.annotation}
    )


def table(name):
    return pd.read_csv(S / name, sep="\t")


def source(d, name, desc):
    out = O / (name + ".tsv")
    d.to_csv(out, sep="\t", index=False)
    PANELS.append(
        {
            "file": out.name,
            "rows": len(d),
            "description": desc,
            "sha256": hashlib.sha256(out.read_bytes()).hexdigest(),
        }
    )


def style(ax, letter, title):
    ax.grid(False, which="both")
    for sp in ax.spines.values():
        sp.set_visible(True)
        sp.set_linewidth(1)
        sp.set_color("black")
    ax.tick_params(axis="both", direction="out", width=0.8, length=3.5, pad=3)
    ax.annotate(
        letter.lower(),
        xy=(0, 1),
        xycoords="axes fraction",
        xytext=(-27 if ax.figure.get_figwidth() * ax.get_position().width < 4 else -36, 3),
        textcoords="offset points",
        fontsize=12,
        weight="bold",
        va="bottom",
        ha="left",
        annotation_clip=False,
    )


def method_handles(methods=M):
    return [
        Line2D([], [], ls="", marker=MK[m], color=C[m], markersize=5, label=LABEL[m])
        for m in methods
    ]


def _collision_count(ax, bb):
    """Check actual data marks, paths, patches and in-frame annotations in display coordinates."""
    n = 0
    for col in ax.collections:
        if not col.get_visible():
            continue
        off = np.asarray(col.get_offsets(), dtype=float)
        if off.ndim == 2 and off.shape[1] == 2 and len(off):
            pts = col.get_offset_transform().transform(off)
            sizes = col.get_sizes() if hasattr(col, "get_sizes") else []
            radius = (np.sqrt(max(sizes)) * 0.5 * ax.figure.dpi / 72 + 1.3) if len(sizes) else 2
            hit = (
                (pts[:, 0] >= bb.x0 - radius)
                & (pts[:, 0] <= bb.x1 + radius)
                & (pts[:, 1] >= bb.y0 - radius)
                & (pts[:, 1] <= bb.y1 + radius)
            )
            n += int(hit.sum())
    for line in ax.lines:
        if line.get_visible():
            path = line.get_transform().transform_path(line.get_path())
            if path.intersects_bbox(bb.expanded(1.025, 1.025), filled=False):
                n += 1
    for patch in ax.patches:
        if patch.get_visible() and patch.get_transform().transform_path(
            patch.get_path()
        ).intersects_bbox(bb, filled=True):
            n += 1
    for text in ax.texts:
        if text.get_visible():
            tb = text.get_window_extent(ax.figure.canvas.get_renderer())
            # Outside titles/panel letters do not count as plot data.
            if ax.bbox.contains(*tb.get_points().mean(axis=0)) and tb.overlaps(bb):
                n += 1
    return n


def key(
    ax,
    handles,
    locs=("upper left", "upper right", "lower left", "lower right"),
    ncol=1,
    fontsize=8.4,
):
    """No shared legends: find an empty position within this subplot."""
    best = None
    for attempt in range(4):
        for loc in locs:
            old = ax.get_legend()
            if old:
                old.remove()
            leg = ax.legend(
                handles=handles,
                loc=loc,
                ncol=ncol,
                frameon=False,
                fontsize=fontsize,
                handlelength=1.25,
                handletextpad=0.45,
                columnspacing=0.85,
                labelspacing=0.35,
                borderaxespad=0.65,
            )
            ax.figure.canvas.draw()
            bb = leg.get_window_extent(ax.figure.canvas.get_renderer())
            inner = ax.bbox.padded(-2)
            inside = inner.contains(bb.x0, bb.y0) and inner.contains(bb.x1, bb.y1)
            n = _collision_count(ax, bb)
            if inside and n == 0:
                ax._legend_qa = {"location": loc, "ncol": ncol, "collisions": 0, "inside": True}
                return leg
            best = (inside, n, loc)
        # Reserve a genuine blank strip above the observations instead of covering data.
        low, high = ax.get_ylim()
        ax.set_ylim(low, high + (high - low) * 0.21)
    raise RuntimeError(f"No safe in-frame legend: {ax.get_title()}: {best}")


def save(fig, name):
    name = "Figure " + name[7] if name.startswith("Figure_") else name
    fig.canvas.draw()
    rows = []
    # Retain the explicit visibility of text and frame in the standalone vector export.
    for txt in fig.findobj(matplotlib.text.Text):
        if txt.get_visible() and txt.get_alpha() != 0:
            txt.set_alpha(1.0)
    for axis in fig.axes:
        for line in axis.spines.values():
            line.set_alpha(1.0)
        for axis_ in [axis.xaxis, axis.yaxis]:
            for text in axis_.get_ticklabels():
                text.set_fontweight("bold")
    fig.canvas.draw()
    for i, ax in enumerate(fig.axes):
        ax.grid(False, which="both")
        leg = ax.get_legend()
        if leg:
            bb = leg.get_window_extent(fig.canvas.get_renderer())
            inside = ax.bbox.padded(-1).contains(bb.x0, bb.y0) and ax.bbox.padded(-1).contains(
                bb.x1, bb.y1
            )
            collisions = _collision_count(ax, bb)
            assert inside and collisions == 0, (name, i, inside, collisions)
        else:
            inside = None
            collisions = None
        rows.append(
            {
                "panel_index": i,
                "axes_width_mm": ax.get_position().width * fig.get_figwidth() * 25.4,
                "axes_height_mm": ax.get_position().height * fig.get_figheight() * 25.4,
                "legend_present": bool(leg),
                "legend_inside_frame": None if inside is None else bool(inside),
                "legend_data_collisions": collisions,
                "visible_spines": sum(s.get_visible() for s in ax.spines.values()),
                "gridlines_visible": sum(
                    l.get_visible() for l in ax.get_xgridlines() + ax.get_ygridlines()
                ),
                "statistical_annotations": getattr(ax, "_stat_tests", []),
            }
        )
    fig.savefig(
        F / (name + ".svg"),
        format="svg",
        dpi=600,
        facecolor="white",
        metadata={"Date": None, "Creator": "Matplotlib"},
    )
    fig.savefig(
        F / (name + ".pdf"),
        format="pdf",
        dpi=600,
        facecolor="white",
        metadata={"CreationDate": None, "Creator": "Matplotlib", "Author": ""},
    )
    fig.savefig(
        F / (name + ".png"),
        format="png",
        dpi=600,
        facecolor="white",
        metadata={"Software": "Matplotlib"},
    )
    AUDIT.append(
        {
            "figure": name,
            "width_mm": fig.get_figwidth() * 25.4,
            "height_mm": fig.get_figheight() * 25.4,
            "Arial": ARIAL,
            "panels": rows,
        }
    )
    plt.close(fig)


def fig1():
    fig, axes = plt.subplots(3, 2, figsize=(180 / 25.4, 235 / 25.4))
    fig.subplots_adjust(left=0.115, right=0.977, top=0.947, bottom=0.069, wspace=0.41, hspace=0.57)
    a, b, c, d, e, f = axes.ravel()
    cov = pd.read_csv(S / "reference_coverage.tsv", sep="\t").sort_values(["dataset", "sample"])
    # Put whole blood first and tissue second; preserve every sample.
    cov = pd.concat([cov[cov.dataset == "kwok"], cov[cov.dataset == "plaque"]])
    x = np.r_[np.arange(48), np.arange(6) + 50]
    base = np.zeros(len(cov))
    for label in ["positive", "negative", "unknown"]:
        values = 100 * cov[label].to_numpy() / cov.n.to_numpy()
        a.bar(x, values, bottom=base, color=PC[label], width=0.9, linewidth=0)
        base += values
    a.set_xticks([23.5, 52.5], ["Kwok\n48 samples", "Plaque\n6 samples"])
    a.set_xlim(-1, 56)
    a.set_ylim(0, 153)
    a.set_yticks([0, 25, 50, 75, 100])
    a.set_ylabel("Provided cells (%)")
    style(a, "A", "Protein-reference coverage")
    key(
        a,
        [
            Patch(facecolor=PC[t], label=l)
            for t, l in [
                ("positive", "Protein positive"),
                ("negative", "Protein negative"),
                ("unknown", "Unadjudicated"),
            ]
        ],
        ncol=1,
    )
    source(
        cov,
        "Figure1_A",
        "All 54 protein reference partitions; every provided cell remains in the denominator.",
    )
    qc = pd.concat(
        [table("QC_by_sample.tsv"), pd.read_csv(S / "external.tsv", sep="\t")], ignore_index=True
    )[["dataset", "sample", "donor", "provided", "frozen_QC", "alternative_QC"]]
    extra_rng = np.random.default_rng(241226)
    for i, ds in enumerate(["hatje", "kwok", "abc", "plaque", "kaiser", "liu"]):
        z = qc[qc.dataset == ds]
        for j, (domain, color, mark) in enumerate(
            [("frozen_QC", "#008A6C", "o"), ("alternative_QC", "#D55E00", "s")]
        ):
            xx = i + (j - 0.5) * 0.26 + (RNG if i < 4 else extra_rng).uniform(-0.074, 0.074, len(z))
            b.scatter(
                xx,
                100 * z[domain] / z.provided,
                s=15,
                c=color,
                marker=mark,
                alpha=0.75,
                edgecolors="white",
                lw=0.3,
            )
    b.set_xticks(
        range(6),
        ["Hatje", "Kwok", "ABC", "Plaque", "Kaiser", "Liu"],
        rotation=32,
        ha="right",
        rotation_mode="anchor",
    )
    b.set_xlim(-0.5, 5.5)
    b.set_ylim(-5, 137)
    b.set_yticks([0, 25, 50, 75, 100])
    b.set_ylabel("Provided cells retained (%)")
    style(b, "B", "Fixed QC choices")
    key(
        b,
        [
            Line2D([], [], ls="", marker=mark, c=col, markersize=5, label=lab)
            for mark, col, lab in [
                ("o", "#008A6C", "Primary QC"),
                ("s", "#D55E00", "Alternative QC"),
            ]
        ],
    )
    source(
        qc,
        "Figure1_B",
        "All 192 sample or partition records; no extra biological replicates inferred from partition count.",
    )
    protein_rows = []
    for ax, sid, letter, title in zip(
        [c, d, e, f],
        ["S066", "S066_CONV", "S090", "S090_CONV"],
        "CDEF",
        ["S066 acute", "S066 recovery", "S090 acute", "S090 recovery"],
    ):
        z = pd.read_csv(S / f"protein_{sid}.tsv.gz", sep="\t")
        assert (z[["ADT_CD15", "ADT_CD16"]] >= 0).all().all()
        for lab in ["unknown", "negative", "positive"]:
            sub = z[z.protein_reference == lab]
            ax.scatter(
                np.log10(1 + sub.ADT_CD15),
                np.log10(1 + sub.ADT_CD16),
                c=PC[lab],
                s=2.5,
                alpha=0.5,
                lw=0,
                rasterized=False,
            )
        ax.set_xlabel("CD15\nlog10(1 + count)", labelpad=3)
        ax.set_ylabel("CD16\nlog10(1 + count)", labelpad=3)
        ax.set_xlim(-0.08, 4.6)
        ax.set_ylim(-0.08, 3.4)
        ax.set_xticks([0, 1, 2, 3, 4])
        ax.set_yticks([0, 1, 2, 3])
        style(ax, letter, title)
        key(
            ax,
            [
                Line2D([], [], ls="", marker="o", c=PC[t], markersize=4, label=l)
                for t, l in [
                    ("positive", "Positive"),
                    ("negative", "Negative"),
                    ("unknown", "Unadjudicated"),
                ]
            ],
            locs=("lower right",),
            ncol=1,
        )
        protein_rows.append(z[["barcode", "sample", "protein_reference", "ADT_CD15", "ADT_CD16"]])
    source(
        pd.concat(protein_rows),
        "Figure1_CDEF",
        "Measured raw antibody counts in two illustrative pairs; all displayed cells, no subsampling.",
    )
    save(fig, "Figure_1_References_and_QC")


def fig2():
    fig, ax = plt.subplots(2, 2, figsize=(180 / 25.4, 191 / 25.4))
    fig.subplots_adjust(left=0.115, right=0.977, top=0.935, bottom=0.098, wspace=0.43, hspace=0.57)
    a, b, c, d = ax.ravel()
    old = pd.read_csv(S / "method_comparison_by_library.tsv", sep="\t")
    old = old[
        (old.study == "GSE188288")
        & (old.preparation == "Neut")
        & (old.stratum == "frozen_QC")
        & old.method.isin(M)
    ]
    for i, m in enumerate(M):
        z = old[old.method == m].sort_values("donor")
        y = 100 * z.fraction
        a.scatter(
            i + np.linspace(-0.1, 0.1, len(z)),
            y,
            c=C[m],
            marker=MK[m],
            s=25,
            edgecolors="white",
            lw=0.4,
        )
        a.plot([i - 0.2, i + 0.2], [y.median()] * 2, c="black", lw=1.8)
    a.set_xticks(range(4), [LABEL[m] for m in M], rotation=30, ha="right", rotation_mode="anchor")
    a.set_xlim(-0.45, 3.45)
    a.set_ylim(-4, 105)
    a.set_ylabel("Neutrophil calls (%)")
    style(a, "A", "Seven enriched libraries")
    key(a, method_handles())
    source(
        old,
        "Figure2_A",
        "Seven purified-library donors, frozen-QC calling rate; not cell-level reference sensitivity.",
    )
    depth = pd.read_csv(S / "depth_by_library.tsv", sep="\t")
    depth = depth[
        (depth.study == "GSE188288") & (depth.preparation == "Neut") & depth.method.isin(M)
    ].copy()
    order = [1.0, 0.5, 0.25]
    for m in M:
        z = depth[depth.method == m]
        for donor, g in z.groupby("donor"):
            v = g.set_index("molecule_fraction").reindex(order)
            b.plot(range(3), 100 * v.unconditional_fraction_original_qc, c=C[m], lw=0.7, alpha=0.25)
        med = (
            z.groupby("molecule_fraction")
            .unconditional_fraction_original_qc.median()
            .reindex(order)
        )
        b.plot(range(3), 100 * med, c=C[m], marker=MK[m], lw=2, ms=4)
    b.set_xticks(range(3), ["100%", "50%", "25%"])
    b.set_xlabel("Molecules retained")
    b.set_xlim(-0.12, 2.2)
    b.set_ylim(-4, 105)
    b.set_ylabel("Original QC cells called (%)")
    style(b, "B", "Within-donor depth stress")
    key(b, method_handles(), locs=("upper right", "upper left"), ncol=1)
    source(
        depth,
        "Figure2_B",
        "Seven donors, one technical thinning per depth; denominator is original full-depth frozen-QC cell set.",
    )
    met = table("protein_method_metrics_by_sample.tsv")
    z = met[(met.dataset == "kwok") & (met.domain == "frozen_QC") & met.method.isin(M)]
    donor = z.groupby(["donor", "method"], as_index=False).agg(
        recovery=("sensitivity_end_to_end", "mean"), FPR=("FPR_conditional_QC", "mean")
    )
    for axis, value in [(c, "recovery"), (d, "FPR")]:
        for i, m in enumerate(M):
            v = 100 * donor.loc[donor.method == m, value]
            assert v.notna().sum() == (39 if value == "recovery" else 34)
            xx = i + RNG.uniform(-0.185, 0.185, len(v))
            axis.scatter(xx, v, c=C[m], marker=MK[m], s=19, alpha=0.72, edgecolors="white", lw=0.35)
            axis.plot([i - 0.21, i + 0.21], [v.mean()] * 2, c="black", lw=1.8)
        axis.set_xticks(
            range(4), [LABEL[m] for m in M], rotation=30, ha="right", rotation_mode="anchor"
        )
        axis.set_xlim(-0.45, 3.45)
    c.set_ylim(-4, 143)
    c.set_yticks([0, 25, 50, 75, 100])
    c.set_ylabel("Protein-positive recovery (%)")
    style(c, "C", "Protein reference: 39 people")
    d.set_ylim(-0.08, 6.05)
    d.set_yticks([0, 1, 2, 3, 4])
    d.set_ylabel("Negative-control FPR (%)")
    style(d, "D", "Negative reference: 34 people")
    for i, other in enumerate(M[:3]):
        significance(c, i, 3, 131 - i * 12, 1.3, "Figure2_C__SingleR_vs_" + other)
        significance(d, i, 3, 5.4 - i * 0.6, 0.11, "Figure2_D__SingleR_vs_" + other)
    key(c, method_handles(), locs=("center left",))
    key(d, method_handles(), locs=("center left",))
    source(
        donor,
        "Figure2_CD",
        "Equal-participant averages across repeats; 39 positive and 34 usable negative-reference participants.",
    )
    save(fig, "Figure_2_Identity_and_depth")


def fig3():
    fig, ax = plt.subplots(3, 1, figsize=(180 / 25.4, 232 / 25.4))
    fig.subplots_adjust(left=0.14, right=0.978, top=0.957, bottom=0.065, hspace=0.56)
    flow = table("hatje_sample_errors.tsv")
    base = flow[
        (flow.denominator == "nonplatelet")
        & (flow.tissue == "RBCdepl")
        & flow.method.isin(M + ["Author_annotation"])
    ]
    tech = ["10X3prime", "10Xfixed", "Parse", "HIVE"]
    names = ["10x 3′", "Flex", "Parse", "HIVE"]
    methods = M + ["Author_annotation"]
    for axis, dom, letter, title in zip(
        ax[:2],
        ["provided_cell_set", "frozen_QC"],
        "AB",
        ["Before additional RNA QC", "After frozen RNA QC"],
    ):
        z = base[base.domain == dom]
        for j, m in enumerate(methods):
            for i, t in enumerate(tech):
                q = z[(z.method == m) & (z.technology == t)].sort_values("donor")
                xx = np.repeat(i + (j - 2) * 0.14, len(q))
                axis.scatter(
                    xx + np.linspace(-0.038, 0.038, len(q)),
                    q.absolute_error_pp,
                    c=C[m],
                    marker=MK[m],
                    s=29,
                    edgecolors="white" if m != "Author_annotation" else None,
                    lw=0.5,
                )
                axis.plot(
                    [xx[0] - 0.055, xx[0] + 0.055], [q.absolute_error_pp.mean()] * 2, c=C[m], lw=1.8
                )
        axis.set_xticks(range(4), names)
        axis.set_xlim(-0.52, 3.52)
        axis.set_ylim(-4, 84)
        axis.set_yticks([0, 20, 40, 60])
        axis.set_ylabel(
            ("Before QC" if dom == "provided_cell_set" else "After QC")
            + "\nAbsolute flow error (pp)"
        )
        style(axis, letter, title)
        key(axis, method_handles(methods), ncol=3, locs=("upper left", "upper right"))
    source(
        base[base.domain.isin(["provided_cell_set", "frozen_QC"])],
        "Figure3_AB",
        "All matched-flow donor errors in RBC-depleted preparations; HIVE A/B/C are separate donors.",
    )
    retain = table("hatje_source_label_QC_decomposition.tsv")
    retain = retain[(retain.tissue == "RBCdepl") & (retain.domain == "frozen_QC")]
    for j, (field, col, mark) in enumerate(
        [
            ("source_neutrophil_retention", "#008A6C", "o"),
            ("source_other_retention", "#2271B2", "s"),
        ]
    ):
        for i, t in enumerate(tech):
            q = retain[retain.technology == t].sort_values("donor")
            xx = i + (j - 0.5) * 0.2 + np.linspace(-0.05, 0.05, len(q))
            yy = 100 * q[field]
            ax[2].scatter(xx, yy, c=col, marker=mark, s=30, edgecolors="white", lw=0.5)
            ax[2].plot(
                [i + (j - 0.5) * 0.2 - 0.07, i + (j - 0.5) * 0.2 + 0.07],
                [yy.mean()] * 2,
                c=col,
                lw=1.9,
            )
    ax[2].set_xticks(range(4), names)
    ax[2].set_xlim(-0.45, 3.45)
    ax[2].set_ylim(-4, 130)
    ax[2].set_yticks([0, 25, 50, 75, 100])
    ax[2].set_ylabel("Source-labelled cells retained (%)")
    style(ax[2], "C", "Selective retention under frozen QC")
    key(
        ax[2],
        [
            Line2D([], [], ls="", marker=m, c=c, label=l, ms=5)
            for m, c, l in [
                ("o", "#008A6C", "Source neutrophil label"),
                ("s", "#2271B2", "Other source labels"),
            ]
        ],
        ncol=2,
        locs=("upper left", "upper right"),
    )
    source(
        retain,
        "Figure3_C",
        "Source annotation provides a descriptive QC diagnostic only, not independent identity truth.",
    )
    save(fig, "Figure_3_Flow_and_filtering")


def fig4():
    fig, axes = plt.subplots(3, 2, figsize=(180 / 25.4, 235 / 25.4))
    fig.subplots_adjust(left=0.128, right=0.975, top=0.953, bottom=0.086, wspace=0.445, hspace=0.56)
    a, b, c, d, e, f = axes.ravel()
    pairs = table("kwok_all_patient_pairs.tsv")
    pa = pairs[(pairs.domain == "frozen_QC") & pairs.method.isin(M)]
    ids = sorted(pa.patient.unique())
    for j, m in enumerate(M):
        z = pa[pa.method == m].set_index("patient").reindex(ids)
        a.scatter(
            np.arange(9) + (j - 1.5) * 0.18,
            z.method_change_pp,
            c=C[m],
            marker=MK[m],
            s=20,
            edgecolors="white",
            lw=0.25,
        )
    a.axhline(0, c="#7C848B", lw=0.9, ls="--")
    a.set_xticks(
        range(9),
        [p.removeprefix("S") + ("†" if p in ["S066", "S099", "S104"] else "") for p in ids],
        rotation=45,
        ha="right",
        rotation_mode="anchor",
    )
    a.set_xlim(-0.55, 8.55)
    a.set_ylim(-43, 5)
    a.set_yticks([-40, -30, -20, -10, 0])
    a.set_xlabel("Patient ID")
    a.set_ylabel("Convalescent − acute\n(percentage points)")
    style(a, "A", "Nine patient pairs")
    key(a, method_handles(), locs=("lower left", "lower right"), ncol=2, fontsize=8.1)
    source(
        pa,
        "Figure4_A",
        "All nine patients, all four primary methods; dagger denotes a same-batch pair.",
    )
    met = table("protein_method_metrics_by_sample.tsv")
    z = met[
        (met.dataset == "kwok")
        & (met.method == "SingleR_pruned")
        & met.domain.isin(["frozen_QC", "alternative_QC"])
    ]
    dp = z.groupby(["domain", "donor"], as_index=False)[
        ["positive_QC_retention", "negative_QC_retention"]
    ].mean()
    for i, dom in enumerate(["frozen_QC", "alternative_QC"]):
        for j, (field, col, mark) in enumerate(
            [("positive_QC_retention", "#008A6C", "o"), ("negative_QC_retention", "#2271B2", "s")]
        ):
            v = dp.loc[dp.domain == dom, field]
            assert len(v) == 39 and v.notna().sum() == (39 if j == 0 else 34)
            yy = 100 * v.loc[v.notna()]
            xx = i + (j - 0.5) * 0.24 + RNG.uniform(-0.074, 0.074, len(yy))
            b.scatter(xx, yy, c=col, marker=mark, s=18, alpha=0.75, edgecolors="white", lw=0.3)
            b.plot(
                [i + (j - 0.5) * 0.22 - 0.075, i + (j - 0.5) * 0.22 + 0.075],
                [yy.mean()] * 2,
                c="black",
                lw=1.9,
            )
    b.set_xticks([0, 1], ["Primary\nQC", "Alternative\nQC"])
    b.set_xlim(-0.42, 1.42)
    b.set_ylim(-4, 134)
    b.set_yticks([0, 25, 50, 75, 100])
    b.set_ylabel("Reference cells retained (%)")
    style(b, "B", "Denominator retention")
    key(
        b,
        [
            Line2D([], [], ls="", marker=mark, c=col, label=lab, ms=5)
            for mark, col, lab in [
                ("o", "#008A6C", "Protein positive"),
                ("s", "#2271B2", "Protein negative"),
            ]
        ],
        locs=("upper left", "upper right"),
    )
    source(
        dp,
        "Figure4_B",
        "Participant means of positive/negative QC retention. Pooled-cell retention is in Table 2 source data.",
    )
    ps = pairs[
        (pairs.method == "SingleR_pruned")
        & pairs.domain.isin(["provided_cell_set", "frozen_QC", "alternative_QC"])
    ]
    for patient, g in ps.groupby("patient"):
        r = g.set_index("domain").reindex(["provided_cell_set", "frozen_QC", "alternative_QC"])
        same = bool(g.same_batch.iloc[0])
        c.plot(
            range(3),
            r.method_change_pp,
            c=BC["same" if same else "cross"],
            ls="-" if same else "--",
            marker="o" if same else "s",
            lw=1.6 if same else 1.1,
            alpha=0.95 if same else 0.65,
            ms=3.6,
        )
    c.axhline(0, c="#7C848B", lw=0.9, ls="--")
    c.set_xticks(range(3), ["Source\ncells", "Primary\nQC", "Alternative\nQC"])
    c.set_xlim(-0.12, 2.12)
    c.set_ylim(-33, 16)
    c.set_yticks([-30, -20, -10, 0, 10])
    c.set_ylabel("Convalescent − acute\n(percentage points)")
    style(c, "C", "Same method, fixed QC choices")
    significance(c, 1, 2, 3.6, 0.8, "Figure4_C__alternative_vs_frozen")
    batch_handles = [
        Line2D([], [], c=BC["same"], marker="o", ms=4, label="Same batch (3)"),
        Line2D([], [], c=BC["cross"], marker="s", ls="--", ms=4, label="Batch changed (6)"),
    ]
    key(c, batch_handles, locs=("upper left", "upper right"), fontsize=8.2)
    source(
        ps,
        "Figure4_C",
        "Within-patient computational sensitivity; lines across domains are not additional biological time points.",
    )
    dec = table("Kwok_paired_filter_pruning_decomposition.tsv")
    dec = dec[dec.domain == "alternative_QC"].copy()
    dec["same_batch"] = dec.patient.isin(["S066", "S099", "S104"])
    for i, field in enumerate(["selection_change_component_pp", "pruning_change_component_pp"]):
        for same in [False, True]:
            q = dec[dec.same_batch == same]
            xx = (
                i + np.linspace(-0.15, -0.015, len(q))
                if not same
                else i + np.linspace(0.04, 0.15, len(q))
            )
            d.scatter(
                xx,
                q[field],
                c=BC["same" if same else "cross"],
                marker="o" if same else "s",
                s=28,
                edgecolors="white",
                lw=0.4,
            )
        mean = dec[field].mean()
        d.plot([i - 0.18, i + 0.18], [mean] * 2, c="black", lw=2)
    d.set_xticks([0, 1], ["Cell\nselection", "SingleR\nre-pruning"])
    d.set_xlim(-0.45, 1.6)
    d.set_ylim(-2, 36)
    d.set_yticks([0, 10, 20, 30])
    d.axhline(0, c="#7C848B", lw=0.8, ls="--")
    d.set_ylabel("Shift in paired change\n(percentage points)")
    style(d, "D", "Explaining the altered estimate")
    key(d, batch_handles, locs=("upper right", "upper left"), fontsize=8.2)
    source(
        dec,
        "Figure4_D",
        "Previously computed post-comparison algebraic decomposition; no new threshold fitting.",
    )
    add_patient(e, f, ids)
    save(fig, "Figure_4_Patient_consequences")


def fig5():
    fig, axes = plt.subplots(2, 2, figsize=(180 / 25.4, 180 / 25.4))
    fig.subplots_adjust(left=0.118, right=0.976, top=0.938, bottom=0.105, wspace=0.43, hspace=0.57)
    a, b, c, d = axes.ravel()
    abc = table("abc_by_donor_subtype.tsv")
    abc = abc[(abc.domain == "frozen_QC") & abc.method.isin(M)]
    plaque = table("protein_method_metrics_by_sample.tsv")
    plaque = plaque[
        (plaque.dataset == "plaque") & (plaque.domain == "frozen_QC") & plaque.method.isin(M)
    ]
    neg = (
        abc[abc.physical_truth == "negative"]
        .groupby(["method", "donor"], as_index=False)
        .agg(called=("called", "sum"), provided=("provided", "sum"), rejected=("rejected", "sum"))
    )
    neg["FPR_percent"] = 100 * neg.called / neg.provided
    for i, m in enumerate(M):
        z = abc[(abc.physical_truth == "positive") & (abc.method == m)]
        a.scatter(
            i + np.linspace(-0.08, 0.08, len(z)),
            100 * z.detection_all,
            c=C[m],
            marker=MK[m],
            s=32,
            edgecolors="white",
            lw=0.4,
        )
        z = neg[neg.method == m]
        b.scatter(
            i + np.linspace(-0.28, 0.28, len(z)),
            z.FPR_percent,
            c=C[m],
            marker=MK[m],
            s=23,
            edgecolors="white",
            lw=0.4,
        )
        z = plaque[plaque.method == m]
        c.scatter(
            i + np.linspace(-0.24, 0.24, len(z)),
            100 * z.sensitivity_end_to_end,
            c=C[m],
            marker=MK[m],
            s=29,
            edgecolors="white",
            lw=0.4,
        )
        d.scatter(
            i + np.linspace(-0.24, 0.24, len(z)),
            100 * z.FPR_conditional_QC,
            c=C[m],
            marker=MK[m],
            s=29,
            edgecolors="white",
            lw=0.4,
        )
    for ax, letter, title in zip(
        [a, b, c, d],
        "ABCD",
        [
            "ABC: mature positives",
            "ABC: sorted negative controls",
            "Plaque: protein positives",
            "Plaque: protein negatives",
        ],
    ):
        ax.set_xticks(
            range(4), [LABEL[m] for m in M], rotation=30, ha="right", rotation_mode="anchor"
        )
        ax.set_xlim(-0.45, 3.45)
        style(ax, letter, title)
    a.set_ylim(-4, 105)
    a.set_ylabel("ABC recovery (%)")
    b.set_ylim(-3, 103)
    b.set_ylabel("ABC negative-control FPR (%)")
    c.set_ylim(-4, 105)
    c.set_ylabel("Plaque recovery (%)")
    d.set_ylim(-0.025, 0.22)
    d.set_ylabel("Plaque negative-control FPR (%)")
    for ax in [a, b, c, d]:
        key(ax, method_handles())
    source(
        abc[abc.physical_truth == "positive"],
        "Figure5_A",
        "Mature physical positive controls, two donor aliases.",
    )
    source(
        neg,
        "Figure5_B",
        "All mature other-lineage physical negatives by donor alias, including NK errors.",
    )
    source(
        plaque,
        "Figure5_CD",
        "All six measured RNA/protein tissue samples and all independent-control counts.",
    )
    save(fig, "Figure_5_Physical_and_tissue_controls")


# Two extensions of the existing patient figure, plus the new supplement.
def dat(name):
    return pd.read_csv(S / (name + ".tsv"), sep="\t")


def handle(color, m, label):
    return Line2D([], [], ls="", marker=m, c=color, ms=4.6, label=label)


def add_patient(e, f, ids):
    u = dat("bounds")
    X = np.arange(9)
    for i, tag in enumerate(["primary", "alt"]):
        q = u[u.domain == tag].set_index("subject").loc[ids]
        e.scatter(
            X + (i - 0.5) * 0.24,
            q.source_above,
            s=19,
            marker=["o", "s"][i],
            c=["#008A6C", "#D55E00"][i],
            zorder=4,
            edgecolors="white",
            lw=0.35,
        )
        if i == 0:
            before = q.source_above.to_numpy()
        else:
            for j, high in enumerate(q.source_above):
                e.plot([j - 0.12, j + 0.12], [before[j], high], lw=0.85, color="#95A6B2", zorder=1)
    e.axhline(0, c="#626F76", lw=0.8, ls="--")
    e.set_xticks(
        X,
        [x[1:] + ("†" if x in ["S066", "S099", "S104"] else "") for x in ids],
        rotation=45,
        ha="right",
        rotation_mode="anchor",
    )
    e.set_xlim(-0.55, 8.55)
    e.set_ylim(min(-10, before.min() - 4), 42)
    e.set_yticks([-10, 0, 10, 20, 30])
    e.set_xlabel("Patient ID")
    e.set_ylabel("Convalescent estimate minus\nsource upper bound (pp)")
    style(e, "E", "")
    key(
        e,
        [handle("#008A6C", "o", "Primary QC"), handle("#D55E00", "s", "Alternative QC")],
        locs=("upper left",),
        ncol=2,
        fontsize=8.0,
    )
    source(
        u,
        "Figure4_E",
        "Convalescent sample upper bound and pruned SingleR estimates on primary and alternative masks. Positive differences exceed the source upper bound.",
    )
    t = dat("sweep")
    order = ["mtNone", "mt25", "mt20", "mt15", "mt10", "mt5"]
    mat = t.pivot(index="pair", columns="domain", values="change").loc[ids, order]
    for patient, row in mat.iterrows():
        same = patient in ["S066", "S099", "S104"]
        f.plot(
            range(6),
            row,
            c=BC["same" if same else "cross"],
            ls="-" if same else "--",
            alpha=0.72,
            ms=3,
            lw=0.85,
            marker="o" if same else "s",
        )
    f.plot(range(6), mat.mean(axis=0), c="black", lw=1.65, ms=4, marker="D", zorder=4)
    f.axhline(0, c="#7C848B", ls="--", lw=0.8)
    f.set_xlim(-0.25, 5.25)
    f.set_ylim(-34, 15)
    f.set_yticks([-30, -20, -10, 0, 10])
    f.set_xticks(range(6), ["None", "25", "20", "15", "10", "5"])
    f.set_ylabel("Convalescent − acute (pp)")
    f.set_xlabel("Mitochondrial limit (%)")
    style(f, "F", "")
    key(
        f,
        [Line2D([], [], c="black", marker="D", lw=1.65, ms=4, label="Mean")],
        locs=("upper left", "lower right"),
    )
    source(
        t,
        "Figure4_F",
        "Nine patient pairs across mitochondrial limits, keeping source labels fixed. The UMI and detected-gene minima are 300 and 200.",
    )


cmp_methods = ["SingleR", "Seurat", "scANVI", "ScType", "SCN", "CTref"]
cmp_labels = ["SingleR", "Seurat", "scANVI", "ScType", "SCN", "CT refit"]
cmp_colors = ["#008A6C", "#286CA2", "#BC6218", "#7156A3", "#38767E", "#98437D"]
cmp_marks = ["D", "o", "^", "s", "v", "P"]


def panelgrid():
    fig, axes = plt.subplots(2, 2, figsize=(180 / 25.4, 169 / 25.4))
    fig.subplots_adjust(left=0.123, right=0.979, bottom=0.128, top=0.939, wspace=0.43, hspace=0.64)
    return fig, axes.ravel()


def cat(ax, lab, ylimit, yticks, letter, labels=cmp_labels):
    ax.set_ylim(*ylimit)
    ax.set_yticks(yticks)
    ax.set_xlim(-0.5, len(labels) - 0.5)
    if letter == "C" and len(labels) == 7:
        ax.set_xticks(range(len(labels)), labels, ha="center", fontsize=8.0)
    else:
        ax.set_xticks(range(len(labels)), labels, rotation=38, ha="right", rotation_mode="anchor")
    ax.set_ylabel(lab)
    style(ax, letter, "")


def strip(ax, frame, col, ms=cmp_methods, palette=cmp_colors, shapes=cmp_marks):
    for j, m in enumerate(ms):
        vals = frame.loc[frame.method == m, col]
        v = vals.loc[vals.notna()].to_numpy()
        assert len(v) == (34 if len(vals) == 39 and col == "fpr" else len(vals))
        rng = np.random.default_rng(25000 + j)
        x = j + rng.uniform(-0.23, 0.23, len(v))
        ax.scatter(
            x, v, marker=shapes[j], s=16, c=palette[j], alpha=0.75, edgecolors="white", lw=0.28
        )
        ax.plot([j - 0.27, j + 0.27], [v.mean()] * 2, color="black", lw=1.55, zorder=4)


def supplement1():
    fig, (a, b, c, d) = panelgrid()
    z = dat("performance")
    strip(a, z, "recovery")
    cat(a, "Kwok recovery (%)", (-5, 107), [0, 25, 50, 75, 100], "A")
    strip(b, z, "fpr")
    cat(b, "Kwok negative-control FPR (%)", (-0.12, 3.75), [0, 1, 2, 3], "B")
    source(
        z,
        "Supp1_AB",
        "Participant means of end-to-end recovery and false-positive rate in Kwok. Empty FPR indicates no retained negative control.",
    )
    w = dat("ct")
    methods = [
        "CT_Low",
        "CT_High",
        "CT_Low_restricted",
        "CT_High_restricted",
        "CT_Sinha1593",
        "CT_Sinha",
        "CT_SinhaFine",
    ]
    cats = [
        "Low",
        "High",
        "Low\n1,593",
        "High\n1,593",
        "Refit\n1,593",
        "Refit\n2,000",
        "Fine\n2,000",
    ]
    strip(
        c,
        w,
        "rec",
        methods,
        ["#2271B2", "#7854A8", "#2271B2", "#7854A8", "#98437D", "#98437D", "#98437D"],
        ["o", "s", "o", "s", "D", "P", "^"],
    )
    cat(c, "CellTypist recovery (%)", (-5, 107), [0, 25, 50, 75, 100], "C", cats)
    source(
        w,
        "Supp1_C",
        "Participant recovery for default configurations, mean-imputed intersection and separate reference refits. All evaluated on the original QC selection.",
    )
    nk = dat("nk")
    for i, src in enumerate(["BM", "PB"]):
        for j, m in enumerate(cmp_methods):
            pts = nk[(nk.method == m) & (nk.source == src)].sort_values("alias")
            assert len(pts) == 2
            d.scatter(
                j + (i - 0.5) * 0.34 + np.array([-0.08, 0.08]),
                pts.percent,
                marker=("o", "s")[i],
                color=["#2271B2", "#D55E00"][i],
                edgecolors="white",
                lw=0.35,
                s=24,
            )
    cat(d, "kineNK cells called (%)", (-6, 106), [0, 25, 50, 75, 100], "D")
    key(
        d,
        [handle("#2271B2", "o", "Bone marrow"), handle("#D55E00", "s", "Peripheral blood")],
        locs=("center left", "center right"),
        fontsize=8,
    )
    source(
        nk,
        "Supp1_D",
        "Each point is a sorted alias with an available expression matrix. BM and PB need not be the same donors.",
    )
    save(fig, "Supplementary Figure 1")


def supplement2():
    fig, (a, b, c, d) = panelgrid()
    k = dat("kaiser")
    for i, tag in enumerate(["KaiserRecon1", "KaiserRecon2"]):
        for j, m in enumerate(cmp_methods):
            q = k[(k.method == m) & (k.batch == tag)].sort_values("subject")
            a.scatter(
                j + (i - 0.5) * 0.28 + np.linspace(-0.10, 0.10, len(q)),
                q.clr_combo,
                s=16,
                c=["#2271B2", "#008A6C"][i],
                marker=["o", "s"][i],
                edgecolors="white",
                lw=0.3,
                alpha=0.85,
            )
    a.axhline(0.5, c="#606C72", ls="--", lw=0.7)
    cat(a, "Kaiser rank probability", (0.4, 1.03), [0.5, 0.6, 0.7, 0.8, 0.9, 1], "A")
    key(
        a,
        [handle("#2271B2", "o", "Library 1"), handle("#008A6C", "s", "Library 2")],
        locs=("lower left", "lower right"),
        ncol=2,
        fontsize=8.0,
    )
    source(
        k,
        "Supp2_A",
        "Per-sample rank probability for CD15/CD16 in Kaiser. The reference is a protein enrichment endpoint.",
    )
    l = dat("liu")
    strip(b, l, "fpr")
    cat(b, "Liu T/B controls called (%)", (-0.6, 15.5), [0, 3, 6, 9, 12, 15], "B")
    source(
        l,
        "Supp2_B",
        "Per-subject percentage of retained T/B controls called as neutrophils in Liu. Repeated samples have equal weight within subject.",
    )
    q = dat("grid")
    caps = ["5", "10", "15", "20", "25", "uncapped"]
    specs = [
        ("kwok", "#008A6C", "o", "Kwok"),
        ("plaque", "#D55E00", "s", "Plaque"),
        ("kaiser", "#2271B2", "^", "Kaiser"),
        ("liu", "#7854A8", "D", "Liu"),
    ]
    for j, (ds, col, mk, display) in enumerate(specs):
        for i, cap in enumerate(caps):
            z = q[(q.cohort == ds) & (q.cap == cap)].sort_values("mask")
            assert len(z) == 36
            c.scatter(
                i + (j - 1.5) * 0.19 + np.linspace(-0.055, 0.055, len(z)),
                z.pct,
                c=col,
                marker=mk,
                s=7,
                lw=0,
                alpha=0.5,
            )
    c.set_xticks(range(6), ["5", "10", "15", "20", "25", "None"])
    c.set_xlabel("Mitochondrial limit (%)")
    c.set_ylabel("Negative controls retained (%)")
    c.set_xlim(-0.6, 5.6)
    c.set_ylim(-5, 139)
    c.set_yticks([0, 25, 50, 75, 100])
    style(c, "C", "")
    key(
        c,
        [handle(col, mk, disp) for ds, col, mk, disp in specs],
        ncol=2,
        fontsize=8.0,
        locs=("upper left", "upper right"),
    )
    source(
        q,
        "Supp2_C",
        "One pooled negative-control retention per cohort and grid setting. Kaiser and Liu use exploratory controls.",
    )
    h = dat("flow")
    for j, dom in enumerate(["primary", "alt"]):
        z = h[h.domain == dom]
        d.scatter(
            z.final_shift_abs,
            z.worsening,
            c=["#008A6C", "#D55E00"][j],
            marker=["o", "s"][j],
            s=23,
            edgecolors="white",
            lw=0.4,
            alpha=0.9,
            zorder=4,
        )
    d.axhline(0, color="#66747B", lw=0.8)
    d.axhline(5, color="#66747B", lw=0.8, ls="--")
    d.axvline(5, color="#66747B", lw=0.8, ls="--")
    d.set_ylabel("Change in absolute\\nflow error (pp)".replace("\\n", "\n"))
    d.set_xlabel("Absolute RNA shift (pp)")
    d.set_xlim(-1.7, 1.07 * h.final_shift_abs.max())
    d.set_ylim(min(-10, h.worsening.min() - 2), max(31, 1.15 * h.worsening.max()))
    style(d, "D", "")
    key(
        d,
        [handle("#008A6C", "o", "Primary QC"), handle("#D55E00", "s", "Alternative QC")],
        locs=("upper left", "upper right", "lower right"),
        fontsize=8.0,
    )
    source(
        h,
        "Supp2_D",
        "Each point is one Hatje preparation under one filter compared with its own source estimate. All 12 red-cell-depleted preparations are repeated.",
    )
    save(fig, "Supplementary Figure 2")


if __name__ == "__main__":
    for fn in [fig1, fig2, fig3, fig4, fig5, supplement1, supplement2]:
        print(fn.__name__, flush=True)
        fn()
    (P / "audit/panels.json").write_text(json.dumps(PANELS, indent=2), encoding="utf8")
    for obj in AUDIT:
        obj.pop("Arial", None)
    (P / "audit/layout.json").write_text(json.dumps(AUDIT, indent=2), encoding="utf8")
    print("PASS", len(AUDIT), len(PANELS), flush=True)
