"""Render single-panel FigS3B (signal correlation) from the 3 x 22 islet matrix.

The shipped matrix `overlap_correlation.xlsx` contains one row per correlation
pair (Tdt & IF-SST; Tdt & IF-GCG; IF-SST & IF-GCG) and one column per IF islet
(n = 22).  The boxes show the distribution across the 22 islets; whiskers span
the observed minimum and maximum; the numbers above the boxes are medians.  The
two brackets are two-sided paired t-tests across the 22 islets (the third
pairwise comparison, Tdt & IF-SST vs IF-SST & IF-GCG, is not bracketed in the
final figure).

Inputs (read-only):
  Figure_2/Sfigure_3/results/tables/overlap_correlation.xlsx
  Figure_2/Sfigure_3/results/tables/S3B_signal_correlation_plotted_values.csv
  Figure_2/Sfigure_3/results/tables/S3B_signal_correlation_brackets.csv

Run:
    python Figure_2/code/render/render_figS3B.py
Writes FigS3B.pdf/.png/.svg to Figure_2/Sfigure_3/results/panels/FigS3B/.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
RENDERED = HERE.parent                     # .../Figure_2/code/render
FIG2 = HERE.parents[2]                     # .../Figure_2
S3 = FIG2 / "Sfigure_3"                    # .../Figure_2/Sfigure_3
sys.path.insert(0, str(RENDERED))

import matplotlib.pyplot as plt  # noqa: E402

from panel_style import (  # noqa: E402
    COLORS, INK, add_colored_text, apply_style, bracket, save_panel,
)

PLOT = S3 / "results" / "tables"
STATS = S3 / "results" / "tables"
MATRIX = S3 / "results" / "tables" / "overlap_correlation.xlsx"


def render(outdir=None):
    outdir = Path(outdir) if outdir is not None else S3 / "results" / "panels" / "FigS3B"
    values = pd.read_csv(PLOT / "S3B_signal_correlation_plotted_values.csv")
    brackets = pd.read_csv(STATS / "S3B_signal_correlation_brackets.csv")

    groups = ["Tdt & IF-SST", "Tdt & IF-GCG", "IF-SST & IF-GCG"]
    assert list(values["group"]) == groups, list(values["group"])
    matrix = pd.read_excel(MATRIX, header=None).to_numpy(float)
    assert matrix.shape == (3, 22), matrix.shape
    medians = np.median(matrix, axis=1)
    assert np.allclose(values["plotted_value"].to_numpy(float),
                       np.round(medians, 2)), (medians, values["plotted_value"].tolist())
    assert list(brackets["bracket_label"]) == ["p < 0.001", "p < 0.001"], \
        list(brackets["bracket_label"])

    # ---- draw ------------------------------------------------------------ #
    apply_style(font_size=11, axes_labelsize=12.5, xtick_labelsize=11.0,
                ytick_labelsize=11.0)
    # Portrait canvas: height:width = 1.2:1 (1500 x 1800 px at 300 dpi).
    fig, ax = plt.subplots(figsize=(5.0, 6.0))
    fig.subplots_adjust(left=0.175, right=0.965, top=0.87, bottom=0.25)

    x = np.arange(len(groups))
    box_colors = [COLORS["s3_red"], COLORS["s3_grey"], COLORS["s3_grey"]]
    bp = ax.boxplot(
        [matrix[i] for i in range(3)],
        positions=x, widths=0.46, patch_artist=True,
        whis=(0, 100), showfliers=False,
        boxprops=dict(edgecolor="#333333", linewidth=1.0),
        whiskerprops=dict(color=INK, linewidth=1.0),
        capprops=dict(color=INK, linewidth=1.0),
        medianprops=dict(color=INK, linewidth=1.5),
    )
    for patch, color in zip(bp["boxes"], box_colors):
        patch.set_facecolor(color)

    # printed values: median above each box; upper whisker spans the max
    for xi, med, group_vals in zip(x, medians, matrix):
        ax.text(xi, float(np.max(group_vals)) + 0.025, f"{med:.2f}",
                ha="center", va="bottom", fontsize=12.5, color=INK, zorder=5)

    ax.set_xticks(x)
    ax.set_xticklabels(groups, rotation=35, ha="right",
                       rotation_mode="anchor")
    ax.set_xlim(-0.62, len(groups) - 0.38)
    ax.set_ylim(0.0, 1.20)
    ax.set_yticks([0.0, 0.5, 1.0])
    ax.set_yticklabels(["0.0", "0.5", "1.0"])
    ax.set_ylabel("ROI-mean correlation")

    for spine in ("top", "right"):
        ax.spines[spine].set_visible(True)
    ax.tick_params(axis="both", which="both", direction="out", length=3.2,
                   width=0.9, top=True, right=True)
    ax.tick_params(axis="x", pad=4)
    ax.tick_params(axis="y", pad=3)

    # two-sided paired t-tests across the 22 islets
    bracket(ax, 0, 1, 1.060, 0.025, "p < 0.001", fontsize=10.5,
            text_offset=0.012)
    bracket(ax, 1, 2, 0.840, 0.025, "p < 0.001", fontsize=10.5, text_offset=0.012)

    add_colored_text(ax, [("Signal Correlation", INK, "normal")],
                     y=1.155, fontsize=15.0)

    written = save_panel(
        fig, outdir, "FigS3B",
        title="FigS3B | Signal correlation (22 islets; medians; two-sided paired t-tests)",
    )
    print("FigS3B medians:", [round(float(v), 6) for v in medians])
    print("FigS3B shipped brackets:",
          [(a, b, lab) for a, b, lab in zip(brackets.group_a,
                                            brackets.group_b,
                                            brackets.bracket_label)])
    return written


if __name__ == "__main__":
    render()
    print("Done.")
