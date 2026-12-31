"""Render single-panel FigS4B / FigS4D from the current tables.

FigS4B  weighted 1/n manual origin composition for the 22 post-hoc IF islets
        (delta 75.38 %, FAC 27.11 %, neither 21.11 %; FAC vs neither P = 0.283,
        n.s.; updated 2026-12-31 for the adopted CYN M4-I3 annotation).
        Style adapted from the original 22/40-islet boxplot scripts.
FigS4D  K-score k = 1-10 sensitivity (22 IF islets, 963 fast-only events).
        Adapted from ``Figure_2/data/2D/analysis/fig2_radial_analysis.py``
        (``combined_k``): two stacked panels K(delta)-K(alpha) and K(delta)-K(FAC),
        full-range box-whiskers, per-islet jitter + connecting lines, per-k
        paired-t P labels, k = 5 highlighted as "reported in main text".
        P labels follow the final-figure precision; exact P/t/df are in README.

Inputs (read-only):
  Sfigure_4/results/tables/FigS4B_weighted_per_islet_if22.csv
  Sfigure_4/results/tables/FigS4B_weighted_boxplot_summary_if22.csv
  Sfigure_4/results/tables/FigS4B_weighted_pairwise_tests.csv
  Sfigure_4/results/tables/FigS4_Kscore_k1to10_differences.csv
  Sfigure_4/results/tables/FigS4_Kscore_k1to10_islet_scores.csv
  Sfigure_4/results/tables/FigS4_Kscore_k1to10_statistics.csv

Run:
    python Figure_2/code/render/render_figS4_panels.py
    python Figure_2/code/render/render_figS4_panels.py --only FigS4B
Writes FigS4B / FigS4D .pdf/.png/.svg to the matching
Figure_2/Sfigure_4/results/panels/<PanelID>/ folder.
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
S4 = FIG2 / "Sfigure_4"                    # .../Figure_2/Sfigure_4
sys.path.insert(0, str(RENDERED))

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from matplotlib.transforms import blended_transform_factory  # noqa: E402

from panel_style import (  # noqa: E402
    COLORS, INK, add_colored_text, add_plain_text, apply_style, bracket,
    fmt_p_2sig, save_panel,
)

PLOT = S4 / "results" / "tables"
STATS = S4 / "results" / "tables"


# --------------------------------------------------------------------------- #
# FigS4B — weighted delta / FAC / neither, 22 post-hoc IF islets
# --------------------------------------------------------------------------- #
def render_figs4b(outdir=None):
    outdir = Path(outdir) if outdir is not None else S4 / "results" / "panels" / "FigS4B"
    per = pd.read_csv(PLOT / "FigS4B_weighted_per_islet_if22.csv")
    summary = pd.read_csv(
        PLOT / "FigS4B_weighted_boxplot_summary_if22.csv").set_index("metric")
    tests = pd.read_csv(STATS / "FigS4B_weighted_pairwise_tests.csv").set_index(
        "comparison")

    assert len(per) == 22, len(per)
    assert int(per["n_waves"].sum()) == 955, per["n_waves"].sum()
    assert int((per["drug"] == "GCG").sum()) == 12
    assert int((per["drug"] == "CYN").sum()) == 10
    assert int(per.groupby(["drug", "mouse"]).ngroups) == 10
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

    p_df = float(tests.loc["delta_w_vs_fac_w", "p_t"])
    p_dn = float(tests.loc["delta_w_vs_neither_w", "p_t"])
    p_fn = float(tests.loc["fac_w_vs_neither_w", "p_t"])
    assert np.isclose(p_df, float(ttest_rel(vals[0], vals[1]).pvalue))
    assert np.isclose(p_dn, float(ttest_rel(vals[0], vals[2]).pvalue))
    assert np.isclose(p_fn, float(ttest_rel(vals[1], vals[2]).pvalue))
    assert p_df < 1e-3 and p_dn < 1e-3 and f"{p_fn:.3f}" == "0.283"

    # ---- draw ------------------------------------------------------------ #
    apply_style(font_size=11, axes_labelsize=12.0, xtick_labelsize=12.5,
                ytick_labelsize=11.5)
    fig, ax = plt.subplots(figsize=(9.0, 5.625))
    fig.subplots_adjust(left=0.105, right=0.975, top=0.82, bottom=0.13)

    positions = np.arange(len(groups))
    for i, ((_, _, _, colour), v) in enumerate(zip(groups, vals)):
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
    ax.set_yticklabels(["0", "50", "100"])

    for i, (_, metric, _, _) in enumerate(groups):
        med = float(summary.loc[metric, "median"])
        ax.text(i, vals[i].max() + 3.0, f"{med:.2f}%", ha="center", va="bottom",
                fontsize=12.0, color=INK, zorder=7)

    h = 2.5
    base_top = ymax + 10.5
    base_low = ymax + 1.5
    bracket(ax, 0, 1, base_top, h, "p < 0.001", fontsize=11, text_offset=1.0)
    bracket(ax, 0, 2, base_top, h, "p < 0.001", fontsize=11, text_offset=1.0)
    bracket(ax, 1, 2, base_low, h, f"p = {p_fn:.3f} (n.s.)", fontsize=11,
            text_offset=1.0)

    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
    ax.tick_params(axis="both", direction="out", length=3.2, pad=4)

    add_colored_text(
        ax,
        [("Wave Initiation across ", INK, "normal"),
         ("FACs", COLORS["fac"], "bold"),
         (", ", INK, "normal"),
         ("\u03b4Cs", COLORS["delta"], "bold")],
        y=1.18, fontsize=15.5,
    )
    add_plain_text(
        ax,
        f"post-hoc IF 22 islets ({int((per.drug == 'GCG').sum())} GCG, "
        f"{int((per.drug == 'CYN').sum())} CYN) \u00b7 weighted 1/n origin weight",
        y=1.068, fontsize=10.5,
    )

    written = save_panel(
        fig, outdir, "FigS4B",
        title="FigS4B | Wave Initiation across FACs, deltaCs (weighted 1/n origin weight, 22 IF islets)",
    )
    print("FigS4B medians (delta/FAC/neither): "
          + " / ".join(f"{float(summary.loc[m, 'median']):.2f}%" for _, m, _, _ in groups))
    print(f"FigS4B p: delta-FAC={p_df:.6g}  delta-neither={p_dn:.6g}  FAC-neither={p_fn:.6g}")
    return written


# --------------------------------------------------------------------------- #
# FigS4D — K-score k = 1-10 robustness (fast-only 963 events)
# --------------------------------------------------------------------------- #
def render_figs4d(outdir=None):
    outdir = Path(outdir) if outdir is not None else S4 / "results" / "panels" / "FigS4D"
    diffs = pd.read_csv(PLOT / "FigS4_Kscore_k1to10_differences.csv")
    scores = pd.read_csv(PLOT / "FigS4_Kscore_k1to10_islet_scores.csv")
    stats = pd.read_csv(STATS / "FigS4_Kscore_k1to10_statistics.csv")

    ks = list(range(1, 11))
    assert sorted(diffs["k"].unique()) == ks
    assert len(diffs) == 220
    assert int(scores.groupby("k")["n_events"].sum().iloc[0]) == 963
    assert scores["mouse"].nunique() == 10
    order = list(dict.fromkeys(zip(diffs["batch"], diffs["islet"])))
    assert len(order) == 22

    def matrix_from_diffs(col):
        piv = diffs.pivot_table(index=["batch", "islet"], columns="k", values=col)
        return piv.loc[order, ks].to_numpy(float)

    mat_da = matrix_from_diffs("delta_minus_alpha")
    mat_df = matrix_from_diffs("delta_minus_frc")

    # independent check: differences = score(delta) - score(other), all k/islets
    for mat, other in ((mat_da, "alpha"), (mat_df, "frc")):
        pv = scores.pivot_table(index=["batch", "islet"], columns="k",
                                values="delta")
        po = scores.pivot_table(index=["batch", "islet"], columns="k",
                                values=other)
        expect = (pv.loc[order, ks] - po.loc[order, ks]).to_numpy(float)
        assert np.allclose(mat, expect, atol=1e-12)

    # per-k paired t-tests: recompute from the per-islet scores and compare
    # with the shipped statistics table (islet level, two-sided paired t)
    sc_delta = scores.pivot_table(index=["batch", "islet"], columns="k",
                                  values="delta").loc[order, ks].to_numpy(float)
    sc_alpha = scores.pivot_table(index=["batch", "islet"], columns="k",
                                  values="alpha").loc[order, ks].to_numpy(float)
    sc_frc = scores.pivot_table(index=["batch", "islet"], columns="k",
                                values="frc").loc[order, ks].to_numpy(float)
    iso = stats[(stats["level"] == "islet") & (stats["k"].isin(ks))]
    p_da = {}
    p_df = {}
    for k in ks:
        zda = iso[(iso["k"] == k) & (iso["comparison"] == "delta_vs_alpha")]
        zdf = iso[(iso["k"] == k) & (iso["comparison"] == "delta_vs_frc")]
        p_da[k] = float(zda["paired_p"].iloc[0])
        p_df[k] = float(zdf["paired_p"].iloc[0])
        assert np.isclose(
            p_da[k], float(ttest_rel(sc_delta[:, k - 1], sc_alpha[:, k - 1]).pvalue))
        assert np.isclose(
            p_df[k], float(ttest_rel(sc_delta[:, k - 1], sc_frc[:, k - 1]).pvalue))
    assert np.isclose(sc_delta - sc_alpha, mat_da, atol=1e-12).all()
    assert np.isclose(sc_delta - sc_frc, mat_df, atol=1e-12).all()

    # ---- draw ------------------------------------------------------------ #
    apply_style(font_size=11.0, axes_labelsize=12.0, xtick_labelsize=11.0,
                ytick_labelsize=11.0)
    fig, axes = plt.subplots(2, 1, figsize=(11.0, 7.0), sharex=True)
    fig.subplots_adjust(left=0.075, right=0.985, top=0.82, bottom=0.105,
                        hspace=0.44)

    rows = [
        (axes[0], mat_da, COLORS["alpha"], p_da,
         [("K(", INK, "normal"), ("\u03b4Cs", COLORS["delta"], "bold"),
          (") - K(", INK, "normal"), ("\u03b1Cs", COLORS["alpha"], "bold"),
          (")", INK, "normal")]),
        (axes[1], mat_df, COLORS["fac"], p_df,
         [("K(", INK, "normal"), ("\u03b4Cs", COLORS["delta"], "bold"),
          (") - K(", INK, "normal"), ("FACs", COLORS["fac"], "bold"),
          (")", INK, "normal")]),
    ]

    rng = np.random.default_rng(7)
    jit = rng.uniform(-0.07, 0.07, size=len(order))

    for ax, mat, colour, pvals, row_label in rows:
        for j in range(len(ks)):
            ax.boxplot(
                [mat[:, j]], positions=[j], widths=0.55, whis=(0, 100),
                showfliers=False, patch_artist=True, zorder=2,
                boxprops=dict(facecolor=colour, edgecolor=colour, alpha=0.20,
                              linewidth=1.4),
                medianprops=dict(color=colour, linewidth=2.0),
                whiskerprops=dict(color=colour, linewidth=1.3),
                capprops=dict(color=colour, linewidth=1.3),
            )
        for i in range(len(order)):
            ax.plot(np.arange(len(ks)) + jit[i], mat[i], color="0.45", lw=0.7,
                    alpha=0.22, zorder=1)
        for j in range(len(ks)):
            ax.scatter(j + jit, mat[:, j], s=18, facecolor="white",
                       edgecolor=colour, linewidth=1.0, zorder=3)

        ax.axhline(0, color="0.65", lw=0.8, zorder=0)
        for j, k in enumerate(ks):
            ax.text(j, 0.925, fmt_p_2sig(pvals[k]), ha="center", va="bottom",
                    fontsize=9.0, color=INK, zorder=7)

        ax.set_xlim(-0.6, len(ks) - 0.4)
        ax.set_ylim(-0.5, 1.0)
        ax.set_yticks([-0.5, 0.0, 0.5, 1.0])
        ax.set_yticklabels(["-0.5", "0", "0.5", "1"])
        ax.set_ylabel("K-score difference")
        for spine in ("top", "right"):
            ax.spines[spine].set_visible(False)
        ax.tick_params(axis="y", direction="out", length=3.0, pad=3)

        add_colored_text(ax, row_label, y=1.14, fontsize=13.5)

        # k = 5 highlight ("reported in main text"); k = 5 sits at x = 4
        rect = Rectangle(
            (3.5, -0.05), 1.0, 1.10,
            transform=blended_transform_factory(ax.transData, ax.transAxes),
            fill=False, edgecolor=COLORS["pink"], linewidth=1.5,
            linestyle=(0, (4, 3)), zorder=5, clip_on=False,
        )
        ax.add_patch(rect)

    # top row: no x tick marks / labels
    axes[0].tick_params(axis="x", which="both", bottom=False, labelbottom=False)
    axes[1].set_xticks(np.arange(len(ks)))
    axes[1].set_xticklabels([str(k) for k in ks])
    axes[1].tick_params(axis="x", direction="out", length=3.0, pad=3)
    axes[1].set_xlabel(r"$k$ (nearest cells)")

    # "reported in main text" legend on the top panel
    leg_rect = Rectangle(
        (0.822, 1.075), 0.032, 0.11,
        transform=axes[0].transAxes, fill=False,
        edgecolor=COLORS["pink"], linewidth=1.4,
        linestyle=(0, (3, 2.5)), zorder=8, clip_on=False,
    )
    axes[0].add_patch(leg_rect)
    axes[0].text(0.862, 1.130, "reported in main text",
                 transform=axes[0].transAxes, ha="left", va="center",
                 fontsize=10.0, color=INK, zorder=8, clip_on=False)

    fig.text(0.5, 0.955, "Robustness of kNN proximity analysis across k",
             ha="center", va="center", fontsize=15.5, color=INK)
    fig.text(
        0.5, 0.908,
        f"22 IF islets (12 GCG, 10 CYN) \u00b7 963 fast-only events \u00b7 "
        "k = 1\u201310 \u00b7 islet-level paired t-tests",
        ha="center", va="center", fontsize=10.5, color="#555555",
    )

    written = save_panel(
        fig, outdir, "FigS4D",
        title="FigS4D | Robustness of kNN proximity analysis across k (963 fast-only events)",
    )
    print("FigS4D delta-alpha p (k=1..10):", [f"{p_da[k]:.4g}" for k in ks])
    print("FigS4D delta-FAC   p (k=1..10):", [f"{p_df[k]:.4g}" for k in ks])
    print("FigS4D labels top:", [fmt_p_2sig(p_da[k]) for k in ks])
    print("FigS4D labels bot:", [fmt_p_2sig(p_df[k]) for k in ks])
    return written


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--only", nargs="+", choices=["FigS4B", "FigS4D"],
        default=None,
        help="Render only the selected panel(s); default: both.",
    )
    args = parser.parse_args(argv)
    todo = args.only or ["FigS4B", "FigS4D"]
    print(f"Rendering {' / '.join(todo)} -> {S4 / 'results' / 'panels'}")
    if "FigS4B" in todo:
        render_figs4b()
    if "FigS4D" in todo:
        render_figs4d()
    print("Done.")


if __name__ == "__main__":
    main()
