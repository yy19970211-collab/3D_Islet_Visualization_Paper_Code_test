"""Render single-panel FigS5 (weighted four-category origin-weight decomposition).

Adapted from ``code/2C_manual_origin/analyze_exact_origin_categories.py``
(``draw_box``): four filled boxplots with seed-7 paired jitter/connecting lines,
full-range whiskers, colour semantics #DC2615 / #1C3D96 / #6A3D9A / #808080,
median labels in rounded white boxes, 9 x 5.625 in canvas.  The bracket layout
follows the final S5 panel (three rows: adjacent pairs; (delta-only, Both) and
(FAC-only, Neither); (delta-only, Neither)), with the six Holm6
family-adjusted P values from ``FigS5_family_check.csv``.

Current values (weighted 1/n, 40 islets, 1572 classifiable baseline waves;
updated 2026-12-31 for the manual-label freeze):
  medians   delta-only 46.07, FAC-only 0.00, Both 23.62, Neither 18.82 %
  means     44.51 / 7.24 / 26.19 / 22.06 %
  sum of medians 88.51 % (medians are not additive; per-islet sums = 100 %)

Inputs (read-only):
  Sfigure_5/results/tables/FigS5_weighted_per_islet_all40.csv
  Sfigure_5/results/tables/FigS5_weighted_boxplot_summary_all40.csv
  Sfigure_5/results/tables/FigS5_weighted_pairwise_tests.csv
  Sfigure_5/results/tables/FigS5_family_check.csv
  Figure_2/results/tables/Fig2C_weighted_boxplot_summary_all40.csv

Run:
    python Figure_2/code/render/render_figS5.py
Writes FigS5.pdf/.png/.svg to Figure_2/Sfigure_5/results/panels/FigS5/.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import ttest_rel

HERE = Path(__file__).resolve()
RENDERED = HERE.parent                     # .../Figure_2/code/render
FIG2 = HERE.parents[2]                     # .../Figure_2
S5 = FIG2 / "Sfigure_5"                    # .../Figure_2/Sfigure_5
sys.path.insert(0, str(RENDERED))

import matplotlib.pyplot as plt  # noqa: E402

from panel_style import (  # noqa: E402
    COLORS, INK, add_colored_text, add_plain_text, apply_style, bracket,
    fmt_p_s5, save_panel,
)

PLOT = S5 / "results" / "tables"
STATS = S5 / "results" / "tables"


def render(outdir=None):
    outdir = Path(outdir) if outdir is not None else S5 / "results" / "panels" / "FigS5"
    per = pd.read_csv(PLOT / "FigS5_weighted_per_islet_all40.csv")
    summary = pd.read_csv(
        PLOT / "FigS5_weighted_boxplot_summary_all40.csv").set_index("metric")
    tests = pd.read_csv(STATS / "FigS5_weighted_pairwise_tests.csv").set_index(
        "comparison")

    assert len(per) == 40, len(per)
    assert int(per["n_waves"].sum()) == 1572
    assert int((per["drug"] == "GCG").sum()) == 23
    assert int((per["drug"] == "CYN").sum()) == 17
    assert int(per.groupby(["drug", "mouse"]).ngroups) == 14
    m4i3 = per[(per["drug"] == "CYN") & (per["islet"] == "M4-I3")].iloc[0]
    assert int(m4i3["n_waves"]) == 53, m4i3["n_waves"]

    groups = [
        ("delta_only_pct", "delta_only", "\u03b4 only", COLORS["delta"]),
        ("fac_only_pct", "fac_only", "FAC only", COLORS["fac"]),
        ("both_pct", "both", "Both", COLORS["both"]),
        ("neither_pct", "neither", "Neither", COLORS["neither"]),
    ]
    vals = [per[c].to_numpy(float) for c, _, _, _ in groups]
    for (_, metric, _, _), v in zip(groups, vals):
        assert np.isclose(float(np.median(v)), float(summary.loc[metric, "median"]))
        assert np.isclose(float(np.percentile(v, 25)), float(summary.loc[metric, "q1"]))
        assert np.isclose(float(np.percentile(v, 75)), float(summary.loc[metric, "q3"]))
        assert np.isclose(float(v.min()), float(summary.loc[metric, "min"]))
        assert np.isclose(float(v.max()), float(summary.loc[metric, "max"]))

    # weighted definitions: per-islet sums = 100 %; means sum = 100 %;
    # delta-only + Both median = delta-associated median;
    # FAC-only + Both median = FAC-associated median (canonical Fig2C medians).
    rowsum = per[[c for c, _, _, _ in groups]].sum(axis=1).to_numpy(float)
    assert np.allclose(rowsum, 100.0, atol=1e-9)
    assert np.isclose(float(np.mean(rowsum)), 100.0)
    delta_assoc = per["delta_only_pct"] + per["both_pct"]
    fac_assoc = per["fac_only_pct"] + per["both_pct"]
    canon = pd.read_csv(FIG2 / "results" / "tables" /
                        "Fig2C_weighted_boxplot_summary_all40.csv").set_index("metric")
    assert np.isclose(float(delta_assoc.median()), float(canon.loc["delta", "median"]), atol=1e-9)
    assert np.isclose(float(fac_assoc.median()), float(canon.loc["fac", "median"]), atol=1e-9)
    med_sum = float(sum(summary.loc[m, "median"] for _, m, _, _ in groups))

    # pairwise two-sided paired t-tests (current table; recomputed here)
    pairs = {
        "delta_only_vs_fac_only": (0, 1),
        "delta_only_vs_both": (0, 2),
        "delta_only_vs_neither": (0, 3),
        "fac_only_vs_both": (1, 2),
        "fac_only_vs_neither": (1, 3),
        "both_vs_neither": (2, 3),
    }
    family = pd.read_csv(STATS / "FigS5_family_check.csv").set_index("comparison")
    p = {}
    for name, (a, b) in pairs.items():
        raw = float(tests.loc[name, "p_t"])
        assert np.isclose(raw, float(ttest_rel(vals[a], vals[b]).pvalue))
        assert np.isclose(raw, float(family.loc[name, "p_raw"]), atol=1e-12)
        p[name] = float(family.loc[name, "p_holm"])
    assert p["delta_only_vs_fac_only"] < 1e-3
    assert all(p[n] >= float(family.loc[n, "p_raw"]) - 1e-12 for n in pairs)

    # ---- draw ------------------------------------------------------------ #
    apply_style(font_size=11, axes_labelsize=12.0, xtick_labelsize=12.5,
                ytick_labelsize=11.5)
    fig, ax = plt.subplots(figsize=(9.0, 5.625))
    fig.subplots_adjust(left=0.105, right=0.975, top=0.82, bottom=0.20)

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
    ax.set_ylim(-3.0, ymax + 24.0)
    ax.set_xlim(-0.6, len(groups) - 0.4)
    ax.set_yticks([0, 50, 100])
    ax.set_yticklabels(["0%", "50%", "100%"])

    # median labels in rounded white boxes (final S5 style)
    for i, (_, metric, _, colour) in enumerate(groups):
        med = float(summary.loc[metric, "median"])
        ypos = med if med >= 5.0 else 3.2
        ax.text(
            i, ypos, f"{med:.2f}%", ha="center", va="center", fontsize=11.5,
            color=colour, fontweight="bold", zorder=9,
            bbox=dict(facecolor="white", edgecolor=colour, alpha=0.95,
                      boxstyle="round,pad=0.22", linewidth=0.9),
        )

    # bracket rows (final S5 layout): adjacent pairs; (delta-only, Both) and
    # (FAC-only, Neither); (delta-only, Neither)
    h = 2.2
    top_off = 1.0
    base1 = ymax + 2.0
    base2 = ymax + 8.0
    base3 = ymax + 14.0
    # row 1
    for (a, b, name) in [(0, 1, "delta_only_vs_fac_only"),
                         (1, 2, "fac_only_vs_both"),
                         (2, 3, "both_vs_neither")]:
        bracket(ax, a, b, base1, h, fmt_p_s5(p[name]), fontsize=10.5,
                text_offset=top_off)
    # row 2
    for (a, b, name) in [(0, 2, "delta_only_vs_both"),
                         (1, 3, "fac_only_vs_neither")]:
        bracket(ax, a, b, base2, h, fmt_p_s5(p[name]), fontsize=10.5,
                text_offset=top_off)
    # row 3
    bracket(ax, 0, 3, base3, h, fmt_p_s5(p["delta_only_vs_neither"]),
            fontsize=10.5, text_offset=top_off)

    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
    ax.tick_params(axis="both", direction="out", length=3.2, pad=4)

    add_colored_text(ax, [("All 40 Annotated Islets", INK, "normal")],
                     y=1.18, fontsize=15.5)
    add_plain_text(
        ax,
        f"{len(per)} islets ({int((per.drug == 'GCG').sum())} GCG, "
        f"{int((per.drug == 'CYN').sum())} CYN) \u00b7 weighted 1/n origin weight",
        y=1.07, fontsize=10.5,
    )

    fig.text(
        0.5, 0.076,
        "Medians are independent and need not sum to 100% (sum = "
        f"{med_sum:.2f}%); per-islet four-category values sum to 100%. "
        "\"Both\" = origin weight on shared \u03b4\u2013FAC (\u03b4FRCs) sites.",
        ha="center", va="top", fontsize=7.8, color="#555555",
    )
    fig.text(
        0.5, 0.036,
        "Pairwise two-sided paired t-tests (n = 40 islets); Holm6 family-adjusted P "
        "shown; raw P in the source table. Boxes: median/IQR; whiskers: full range; "
        "all islets shown.",
        ha="center", va="top", fontsize=7.8, color="#555555",
    )

    written = save_panel(
        fig, outdir, "FigS5",
        title="FigS5 | All 40 Annotated Islets (weighted 1/n origin weight, four categories)",
    )
    print("FigS5 medians (delta-only/FAC-only/Both/Neither): "
          + " / ".join(f"{float(summary.loc[m, 'median']):.2f}%" for _, m, _, _ in groups))
    print(f"FigS5 sum of medians = {med_sum:.2f}%; means = "
          + " / ".join(f"{float(summary.loc[m, 'mean']):.2f}%"
                       for _, m, _, _ in groups))
    print("FigS5 labels: "
          + "; ".join(f"{n}={fmt_p_s5(p[n])}" for n in pairs))
    return written


if __name__ == "__main__":
    render()
    print("Done.")
