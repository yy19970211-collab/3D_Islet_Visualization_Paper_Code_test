r"""Render the Figure S9 panel (23 GCG per-islet site-probability bar charts).

Reads ONLY the current flat result tables under ``Figure_4/Sfigure_9/results/tables/``:
    S9_GCG_per_islet_site_probabilities.csv
    S9_GCG_per_islet_delta_occupancy.csv
    S9_GCG_delta_occupancy_statistics.csv
and writes into ``Figure_4/Sfigure_9/results/panels/FigS9/``:
    FigS9.{pdf,png,svg}
    FigS9_plot_data.xlsx

Layout and styling follow the final Figure S9: one small panel per islet (23
GCG islets), x = origin sites (delta-associated sites in red), two bars
per site (10G grey, 10G+GCG green), per-islet auto-scaled y axis, common legend.
S9 is descriptive; the formal group test is Figure 4E and is not replotted here.

Run from anywhere:
    python Figure_4/Sfigure_9/code/render_figs9.py
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

HERE = Path(__file__).resolve().parent
SF = HERE.parent
FIG4 = SF.parent
TABLES = SF / "results" / "tables"
OUT = SF / "results" / "panels" / "FigS9"

GRAY = "#7f7f7f"
GREEN = "#2ca02c"
RED = "#ff0000"
GENERATED = "2026-12-31"

plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 9,
    "axes.linewidth": 0.9,
    "axes.edgecolor": "#1f1f1f",
    "axes.labelcolor": "#111111",
    "text.color": "#111111",
    "xtick.color": "#111111",
    "ytick.color": "#111111",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "savefig.facecolor": "white",
    "figure.facecolor": "white",
})


def rel(p: Path) -> str:
    return str(p.relative_to(FIG4)).replace("\\", "/")


def write_workbook(path: Path, sources: list[Path], sheets: list[tuple[str, pd.DataFrame]]) -> None:
    readme = pd.DataFrame([
        ("description", "Plot data for Figure S9: per-islet wave-initiation-site probabilities, GCG (23 islets)."),
        ("figure", "Figure S9"),
        ("panel", "FigS9"),
        ("source_result_files", "; ".join(rel(s) for s in sources)),
        ("analysis_type", "plot-data workbook"),
        ("sheet_guide", "site_probabilities_by_islet; delta_occupancy_by_islet; annotation_values"),
        ("final_values_note", "Final fixed values; rebuilt from the canonical result tables in this package."),
        ("figure_status", "Rendered single-panel statistical figures are generated from these tables. "
                          "Final multi-panel composites are not included."),
        ("documentation", "Sfigure_9/results/panels/FigS9/README.md"),
        ("generated", GENERATED),
    ], columns=["field", "value"])
    with pd.ExcelWriter(path, engine="openpyxl") as xw:
        readme.to_excel(xw, sheet_name="README", index=False)
        for name, df in sheets:
            df.to_excel(xw, sheet_name=name, index=False)


def main() -> None:
    prob_path = TABLES / "S9_GCG_per_islet_site_probabilities.csv"
    occ_path = TABLES / "S9_GCG_per_islet_delta_occupancy.csv"
    st_path = TABLES / "S9_GCG_delta_occupancy_statistics.csv"
    df = pd.read_csv(prob_path)
    occ = pd.read_csv(occ_path)
    st = pd.read_csv(st_path)
    color = GREEN
    post = "10G+GCG"
    ncols = 6
    order = df[["mouse", "islet"]].drop_duplicates().sort_values(["mouse", "islet"])
    islets = order["islet"].tolist()
    n = len(islets)
    nrows = int(np.ceil(n / ncols))
    assert n == 23 and len(df) == 120

    fig, axes = plt.subplots(nrows, ncols, figsize=(ncols * 2.7, nrows * 2.7))
    axes = np.atleast_1d(axes).ravel()
    for idx, isl in enumerate(islets):
        ax = axes[idx]
        g = df[df.islet == isl].sort_values("site")
        sites = g["site"].to_numpy()
        before = g["probability_10G"].to_numpy(float)
        after = g["probability_drug"].to_numpy(float)
        x = np.arange(len(sites))
        w = 0.38
        ax.bar(x - w / 2, before, w, color=GRAY, edgecolor="black", linewidth=0.4, zorder=2)
        ax.bar(x + w / 2, after, w, color=color, edgecolor="black", linewidth=0.4, zorder=2)
        ax.set_xticks(x)
        ax.set_xticklabels([str(s) for s in sites], fontsize=7.5)
        for tick, isd in zip(ax.get_xticklabels(), g["is_delta"].to_numpy()):
            if int(isd):
                tick.set_color(RED)
                tick.set_fontweight("bold")
        top = max(before.max(), after.max(), 1e-9)
        ax.set_ylim(0, top * 1.18)
        ax.set_title(isl, fontsize=10.5, fontweight="bold", pad=4)
        ax.tick_params(labelsize=7.5, length=2.5, width=0.8, pad=2)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        if idx % ncols == 0:
            ax.set_ylabel("Fraction of waves", fontsize=8.5, labelpad=3)

    for j in range(n, nrows * ncols):
        axes[j].axis("off")

    handles = [Patch(facecolor=GRAY, edgecolor="black", linewidth=0.6, label="10G"),
               Patch(facecolor=color, edgecolor="black", linewidth=0.6, label=post)]
    fig.suptitle("Per-islet wave-initiation-site distribution, 10G vs 10G+GCG",
                 fontsize=15, y=0.992)
    fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False,
               fontsize=13, bbox_to_anchor=(0.5, 0.004), handlelength=1.5,
               handleheight=0.9, columnspacing=2.0)
    fig.tight_layout(rect=[0, 0.035, 1, 0.965])

    OUT.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "svg"):
        fig.savefig(OUT / f"FigS9.{ext}", facecolor="white")
    fig.savefig(OUT / "FigS9.png", dpi=300, facecolor="white")
    plt.close(fig)

    ann = st.rename(columns={"n": "n_islets", "paired_p": "p_paired_t",
                             "wilcoxon_p": "p_wilcoxon", "sign_p": "p_sign"}).copy()
    ann["n_sites"] = int(len(df))
    ann["source_table"] = "Sfigure_9/results/tables/S9_GCG_delta_occupancy_statistics.csv"
    ann = ann[["panel", "drug", "metric", "cohort", "n_islets", "n_sites",
               "median_10G_pct", "median_drug_pct", "median_change_pp", "mean_change_pp",
               "up", "down", "same", "p_paired_t", "p_wilcoxon", "p_sign", "source_table"]]

    write_workbook(
        OUT / "FigS9_plot_data.xlsx",
        [prob_path, occ_path, st_path],
        [("site_probabilities_by_islet", df),
         ("delta_occupancy_by_islet", occ),
         ("annotation_values", ann)],
    )

    from PIL import Image

    wpx, hpx = Image.open(OUT / "FigS9.png").size
    print(f"rendered FigS9: {wpx}x{hpx} px; {n} islets; wrote plot-data workbook")


if __name__ == "__main__":
    main()
