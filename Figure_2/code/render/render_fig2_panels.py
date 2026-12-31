"""Render single-panel Fig2C and Fig2D from the final tables.

Current state (updated 2026-12-31 manual-label freeze):
  Fig2C  weighted 40-islet medians delta/FAC/neither 76.75 / 28.09 / 18.82 %;
         three pairwise tests use the Holm3 family check (m=3);
         FAC vs neither Holm P = 0.0342 (significant after the annotation update).
  Fig2D  fast-only k = 5 K-score, 22 IF islets, 963 non-empty events (unchanged);
         the three islet-level comparisons use the Holm3 family check (m=3),
         including FAC vs alpha (P = 0.020).

Adapted from
  * ``code/2C_manual_origin/plot_per_islet_origin_boxplot_all40.py``
    (weighted 1/n manual origin box/paired-point style; 9 x 5.625 in canvas;
    colours #DC2615 / #1C3D96 / #808080; seed-7 jitter; full-range whiskers).
  * ``Figure_2/code/2D/fig2_radial_analysis.py``
    (K-score box-whisker + paired lines; 6.2 x 4.2 in canvas; colours
    #DC2615 / #1C3D96 / #1B993A; k = 5, 22 islets).

Styling is aligned to the final Figure 2 panels (coloured title words, bracket
placement, median labels) while every numeric annotation comes from the current
tables:
  Fig2C  -> Figure_2/results/tables/Fig2C_weighted_per_islet_all40.csv
            Figure_2/results/tables/Fig2C_weighted_boxplot_summary_all40.csv
            Figure_2/results/tables/Fig2C_weighted_pairwise_tests.csv
            Figure_2/results/tables/Fig2C_family_check.csv
  Fig2D  -> Figure_2/results/tables/Fig2D_Kscore_k5_islet_scores.csv
            Figure_2/results/tables/Fig2D_Kscore_k5_statistics.csv
            Figure_2/results/tables/Fig2D_family_check.csv

Run from anywhere:
    python Figure_2/code/render/render_fig2_panels.py
    python Figure_2/code/render/render_fig2_panels.py --only Fig2C
Writes Fig2C.pdf/.png/.svg to Figure_2/results/panels/Fig2C/ and
Fig2D.pdf/.png/.svg to Figure_2/results/panels/Fig2D/.
Data/result tables are only read, never written.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import ttest_rel

HERE = Path(__file__).resolve()
RENDERED = HERE.parent                     # .../Figure_2/code/render
FIG2 = HERE.parents[2]                     # .../Figure_2
sys.path.insert(0, str(RENDERED))

import matplotlib.pyplot as plt  # noqa: E402

from panel_style import (  # noqa: E402
    COLORS, INK, add_colored_text, add_plain_text, apply_style, bracket,
    save_panel,
)

PLOT = FIG2 / "results" / "tables"
STATS = FIG2 / "results" / "tables"


# --------------------------------------------------------------------------- #
# Fig2C — weighted per-islet delta / FAC / neither, all 40 islets
# --------------------------------------------------------------------------- #
def render_fig2c(outdir=None):
    outdir = Path(outdir) if outdir is not None else FIG2 / "results" / "panels" / "Fig2C"
    per = pd.read_csv(PLOT / "Fig2C_weighted_per_islet_all40.csv")
    summary = pd.read_csv(
        PLOT / "Fig2C_weighted_boxplot_summary_all40.csv").set_index("metric")
    tests = pd.read_csv(STATS / "Fig2C_weighted_pairwise_tests.csv")
    tests = tests[tests["set"] == "all40"].set_index("comparison")

    # ---- integrity checks on the current tables -------------------------- #
    assert len(per) == 40, len(per)
    assert int(per["n_waves"].sum()) == 1572, per["n_waves"].sum()
    assert int((per["drug"] == "GCG").sum()) == 23
    assert int((per["drug"] == "CYN").sum()) == 17
    assert int(per.groupby(["drug", "mouse"]).ngroups) == 14
    m4i3 = per[(per["drug"] == "CYN") & (per["islet"] == "M4-I3")].iloc[0]
    assert int(m4i3["n_waves"]) == 53, m4i3["n_waves"]

    groups = [
        ("delta_pct", "delta", "\u03b4Cs", COLORS["delta"]),
        ("fac_pct", "fac", "FACs", COLORS["fac"]),
        ("neither_pct", "neither", "Neither", COLORS["neither"]),
    ]
    vals = [per[c].to_numpy(float) for c, _, _, _ in groups]
    for (_, metric, _, _), v in zip(groups, vals):
        assert np.isclose(float(np.median(v)), float(summary.loc[metric, "median"]))
        assert np.isclose(float(np.percentile(v, 25)), float(summary.loc[metric, "q1"]))
        assert np.isclose(float(np.percentile(v, 75)), float(summary.loc[metric, "q3"]))
        assert np.isclose(float(v.min()), float(summary.loc[metric, "min"]))
        assert np.isclose(float(v.max()), float(summary.loc[metric, "max"]))

    fc = pd.read_csv(STATS / "Fig2C_family_check.csv").set_index("comparison")
    p_df = float(fc.loc["delta_w_vs_fac_w", "p_holm"])
    p_dn = float(fc.loc["delta_w_vs_neither_w", "p_holm"])
    p_fn = float(fc.loc["fac_w_vs_neither_w", "p_holm"])
    # raw P values agree with independent paired t-tests; labels use Holm (m=3)
    assert np.isclose(float(fc.loc["delta_w_vs_fac_w", "p_raw"]), float(ttest_rel(vals[0], vals[1]).pvalue))
    assert np.isclose(float(fc.loc["delta_w_vs_neither_w", "p_raw"]), float(ttest_rel(vals[0], vals[2]).pvalue))
    assert np.isclose(float(fc.loc["fac_w_vs_neither_w", "p_raw"]), float(ttest_rel(vals[1], vals[2]).pvalue))
    assert p_df < 1e-3 and p_dn < 1e-3
    p_fn_label = f"p = {p_fn:.4f}" + ("" if p_fn < 0.05 else " (n.s.)")

    # ---- draw ------------------------------------------------------------ #
    apply_style(font_size=11, axes_labelsize=12.0, xtick_labelsize=12.5,
                ytick_labelsize=11.5)
    fig, ax = plt.subplots(figsize=(9.0, 5.625))
    fig.subplots_adjust(left=0.105, right=0.975, top=0.83, bottom=0.13)

    positions = np.arange(len(groups))
    for i, ((col, _, _, colour), v) in enumerate(zip(groups, vals)):
        ax.boxplot(
            [v], positions=[i], widths=0.5, whis=(0, 100), showfliers=False,
            patch_artist=True, zorder=2,
            boxprops=dict(facecolor=colour, edgecolor=colour, alpha=0.22,
                          linewidth=1.6),
            medianprops=dict(color=colour, linewidth=2.2),
            whiskerprops=dict(color=colour, linewidth=1.4),
            capprops=dict(color=colour, linewidth=1.4),
        )

    rng = np.random.default_rng(7)
    jit = rng.uniform(-0.055, 0.055, size=len(per))
    rows = per[[c for c, _, _, _ in groups]].to_numpy(float)
    for row, j in zip(rows, jit):
        ax.plot(positions + j, row, color="0.35", lw=0.9, alpha=0.20, zorder=1)
    for i, ((_, _, _, colour), v) in enumerate(zip(groups, vals)):
        ax.scatter(i + jit, v, s=24, facecolor="white", edgecolor=colour,
                   linewidth=1.1, zorder=3)

    ax.set_xticks(positions)
    ax.set_xticklabels([lab for _, _, lab, _ in groups])
    for tick, (_, _, _, colour) in zip(ax.get_xticklabels(), groups):
        tick.set_color(colour)

    ax.set_ylabel("Origin weight per islet (%)")
    ymax = float(max(v.max() for v in vals))
    ax.set_ylim(-3.0, ymax + 25.0)
    ax.set_xlim(-0.6, len(groups) - 0.4)
    ax.set_yticks([0, 50, 100])
    ax.set_yticklabels(["0%", "50%", "100%"])

    # median labels above each group's full-range whisker (final Fig2C style)
    for i, (_, metric, _, _) in enumerate(groups):
        med = float(summary.loc[metric, "median"])
        ax.text(i, vals[i].max() + 3.0, f"{med:.2f}%", ha="center", va="bottom",
                fontsize=12.0, color=INK, zorder=7)

    # brackets: top row delta-FAC / delta-neither, lower row FAC-neither
    h = 2.5
    base_top = ymax + 10.5
    base_low = ymax + 1.5
    bracket(ax, 0, 1, base_top, h, "p < 0.001", fontsize=11, text_offset=1.0)
    bracket(ax, 0, 2, base_top, h, "p < 0.001", fontsize=11, text_offset=1.0)
    bracket(ax, 1, 2, base_low, h, p_fn_label, fontsize=11,
            text_offset=1.0)

    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
    ax.tick_params(axis="both", direction="out", length=3.2, pad=4)

    add_colored_text(
        ax,
        [("Wave Initiation from ", INK, "normal"),
         ("\u03b4Cs", COLORS["delta"], "bold"),
         (", ", INK, "normal"),
         ("FACs", COLORS["fac"], "bold")],
        y=1.17, fontsize=15.5,
    )
    add_plain_text(
        ax,
        f"{len(per)} islets ({int((per.drug == 'GCG').sum())} GCG, "
        f"{int((per.drug == 'CYN').sum())} CYN) \u00b7 weighted 1/n origin weight",
        y=1.07, fontsize=10.5,
    )

    written = save_panel(
        fig, outdir, "Fig2C",
        title="Fig2C | Wave Initiation from \u03b4Cs, FACs (weighted 1/n origin weight, 40 islets)",
    )
    print("Fig2C medians (delta/FAC/neither): "
          f"{vals[0].mean():.2f} / {vals[1].mean():.2f} / {vals[2].mean():.2f} (means)")
    print("Fig2C median labels: "
          + " / ".join(f"{float(summary.loc[m, 'median']):.2f}%" for _, m, _, _ in groups))
    print(f"Fig2C Holm3 p: delta-FAC={p_df:.6g}  delta-neither={p_dn:.6g}  "
          f"FAC-neither={p_fn:.6g}")
    return written


# --------------------------------------------------------------------------- #
# Fig2D — K-score at k = 5 across delta / FAC / alpha, fast-only 963 events
# --------------------------------------------------------------------------- #
def render_fig2d(outdir=None):
    outdir = Path(outdir) if outdir is not None else FIG2 / "results" / "panels" / "Fig2D"
    scores = pd.read_csv(PLOT / "Fig2D_Kscore_k5_islet_scores.csv")
    stats = pd.read_csv(STATS / "Fig2D_Kscore_k5_statistics.csv")
    stats = stats[stats["level"] == "islet"].set_index("comparison")
    family = pd.read_csv(STATS / "Fig2D_family_check.csv").set_index("comparison")

    assert len(scores) == 22, len(scores)
    assert int(scores["n_events"].sum()) == 963, scores["n_events"].sum()
    assert scores["mouse"].nunique() == 10
    assert int((scores["batch"] == "GCG").sum()) == 12
    assert int((scores["batch"] == "CYN").sum()) == 10

    groups = [
        ("delta", "delta", "\u03b4Cs", COLORS["delta"]),
        ("frc", "fac", "FACs", COLORS["fac"]),
        ("alpha", "alpha", "\u03b1Cs", COLORS["alpha"]),
    ]
    vals = [scores[c].to_numpy(float) for c, _, _, _ in groups]

    def p_raw_for(a, b):
        return float(stats.loc[f"{a}_vs_{b}", "paired_p"])

    def p_holm_for(a, b):
        return float(family.loc[f"{a}_vs_{b}", "p_holm"])

    raw = [p_raw_for("delta", "alpha"), p_raw_for("delta", "frc"), p_raw_for("frc", "alpha")]
    p_da = p_holm_for("delta", "alpha")
    p_df = p_holm_for("delta", "frc")
    p_fa = p_holm_for("frc", "alpha")
    # raw P values agree with independent paired t-tests; labels use Holm (m=3)
    for got, (a, b) in zip(
        raw,
        (("delta", "alpha"), ("delta", "frc"), ("frc", "alpha")),
    ):
        assert np.isclose(got, float(ttest_rel(scores[a], scores[b]).pvalue))
    assert np.isclose(p_da, 0.00014187116238231813)
    assert np.isclose(p_df, 0.0015437650453189503)
    assert np.isclose(p_fa, 0.019580941840916424)
    assert scores["alpha"].median() < scores["frc"].median() < scores["delta"].median()
    # group medians / means agree with the shipped statistics table
    assert np.isclose(scores["delta"].median(), float(stats.loc["delta_vs_alpha", "median_A"]))
    assert np.isclose(scores["alpha"].median(), float(stats.loc["delta_vs_alpha", "median_B"]))
    assert np.isclose(scores["frc"].median(), float(stats.loc["delta_vs_frc", "median_B"]))
    assert np.isclose(scores["delta"].mean(), float(stats.loc["delta_vs_alpha", "mean_A"]))
    assert np.isclose(scores["alpha"].mean(), float(stats.loc["delta_vs_alpha", "mean_B"]))
    assert np.isclose(scores["frc"].mean(), float(stats.loc["delta_vs_frc", "mean_B"]))

    # ---- draw ------------------------------------------------------------ #
    apply_style(font_size=10, axes_labelsize=11.5, xtick_labelsize=11.0,
                ytick_labelsize=10.5)
    # Requested final Figure 2D layout: 3:2 canvas and axes box, no subtitle.
    fig, ax = plt.subplots(figsize=(6.0, 4.0))
    fig.subplots_adjust(left=0.16, right=0.98, top=0.80, bottom=0.145)

    positions = np.arange(len(groups))
    for i, ((_, _, _, colour), v) in enumerate(zip(groups, vals)):
        ax.boxplot(
            [v], positions=[i], widths=0.5, whis=(0, 100), showfliers=False,
            patch_artist=True, zorder=2,
            boxprops=dict(facecolor=colour, edgecolor=colour, alpha=0.22,
                          linewidth=1.5),
            medianprops=dict(color=colour, linewidth=2.0),
            whiskerprops=dict(color=colour, linewidth=1.3),
            capprops=dict(color=colour, linewidth=1.3),
        )

    rng = np.random.default_rng(7)
    jit = rng.uniform(-0.06, 0.06, size=len(scores))
    rows = scores[[c for c, _, _, _ in groups]].to_numpy(float)
    for row, j in zip(rows, jit):
        ax.plot(positions + j, row, color="0.45", lw=0.8, alpha=0.30, zorder=1)
    for i, ((_, _, _, colour), v) in enumerate(zip(groups, vals)):
        ax.scatter(i + jit, v, s=26, facecolor="white", edgecolor=colour,
                   linewidth=1.1, zorder=3)

    ax.axhline(0, color="0.65", lw=0.8, zorder=0)
    ax.set_xticks(positions)
    ax.set_xticklabels([lab for _, _, lab, _ in groups])
    for tick, (_, _, _, colour) in zip(ax.get_xticklabels(), groups):
        tick.set_color(colour)
    ax.set_ylabel("kNN spatial score")

    allv = np.concatenate(vals)
    lo, hi = float(allv.min()), float(allv.max())
    span = hi - lo
    base = hi + 0.07 * span
    step = 0.14 * span
    bh = 0.035 * span
    # lower row: adjacent pairs; upper row: delta-alpha
    bracket(ax, 0, 1, base, bh, f"p = {p_df:.3f}", fontsize=9.5,
            text_offset=0.012 * span)
    bracket(ax, 1, 2, base, bh, f"p = {p_fa:.3f}", fontsize=9.5,
            text_offset=0.012 * span)
    bracket(ax, 0, 2, base + step, bh, "p < 0.001", fontsize=9.5,
            text_offset=0.012 * span)

    ax.set_ylim(lo - 0.10 * span, base + 2.1 * step)
    ax.set_xlim(-0.6, len(groups) - 0.4)
    ax.set_yticks([-0.2, 0.0, 0.6, 1.2])
    ax.set_yticklabels(["-0.2", "0", "0.6", "1.2"])
    ax.set_box_aspect(2 / 3)  # x:y = 3:2
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
    ax.tick_params(axis="both", direction="out", length=3.0, pad=3)

    add_colored_text(
        ax,
        [("K-score across ", INK, "normal"),
         ("\u03b4Cs", COLORS["delta"], "bold"),
         (", ", INK, "normal"),
         ("FACs", COLORS["fac"], "bold"),
         (", ", INK, "normal"),
         ("\u03b1Cs", COLORS["alpha"], "bold")],
        y=1.175, fontsize=14.5,
    )
    written = save_panel(
        fig, outdir, "Fig2D",
        title="Fig2D | K-score across deltaCs, FACs, alphaCs (k = 5, 963 fast-only events)",
    )
    print("Fig2D medians (delta/FAC/alpha): "
          + " / ".join(f"{np.median(v):.4f}" for v in vals))
    print(f"Fig2D Holm3 p: delta-alpha={p_da:.6g}  delta-FAC={p_df:.6g}  FAC-alpha={p_fa:.6g}")
    return written


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--only", nargs="+", choices=["Fig2C", "Fig2D"], default=None,
        help="Render only the selected panel(s); default: both.",
    )
    args = parser.parse_args(argv)
    todo = args.only or ["Fig2C", "Fig2D"]
    print(f"Rendering {' / '.join(todo)} -> {FIG2 / 'results' / 'panels'}")
    if "Fig2C" in todo:
        render_fig2c()
    if "Fig2D" in todo:
        render_fig2d()
    print("Done.")


if __name__ == "__main__":
    main()
