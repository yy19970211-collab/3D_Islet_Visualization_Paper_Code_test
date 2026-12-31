r"""Render the Figure S10 panel (16 CYN per-islet site-probability bar charts).

Reads ONLY the current flat result tables under ``Figure_4/Sfigure_10/results/tables/``:
    S10_CYN_per_islet_site_probabilities.csv
    S10_CYN_per_islet_delta_occupancy.csv
    S10_CYN_delta_occupancy_statistics.csv
and writes into ``Figure_4/Sfigure_10/results/panels/FigS10/``:
    FigS10.{pdf,png,svg}
    FigS10_plot_data.xlsx

Layout and styling follow the final Figure S10: one small panel per islet (16 CYN
islets; 17 recorded, M4-I2 excluded), x = origin sites (delta-associated
sites in red), two bars per site (10G grey, 10G+CYN blue) on a common 0-100 %
scale, common legend.  S10 is descriptive; the formal group test is Figure 4F and
is not replotted here.

Run from anywhere:
    python Figure_4/Sfigure_10/code/render_figs10.py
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
OUT = SF / "results" / "panels" / "FigS10"

GRAY = "#7f7f7f"
BLUE = "#1f77b4"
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
        ("description", "Plot data for Figure S10: per-islet wave-initiation-site probabilities, CYN (16 islets)."),
        ("figure", "Figure S10"),
        ("panel", "FigS10"),
        ("source_result_files", "; ".join(rel(s) for s in sources)),
        ("analysis_type", "plot-data workbook"),
        ("sheet_guide", "site_probabilities_by_islet; delta_occupancy_by_islet; annotation_values"),
        ("final_values_note", "Final fixed values; rebuilt from the canonical result tables in this package."),
        ("figure_status", "Rendered single-panel statistical figures are generated from these tables. "
                          "Final multi-panel composites are not included."),
        ("documentation", "Sfigure_10/results/panels/FigS10/README.md"),
        ("generated", GENERATED),
    ], columns=["field", "value"])
    with pd.ExcelWriter(path, engine="openpyxl") as xw:
        readme.to_excel(xw, sheet_name="README", index=False)
        for name, df in sheets:
            df.to_excel(xw, sheet_name=name, index=False)


def main() -> None:
    prob_path = TABLES / "S10_CYN_per_islet_site_probabilities.csv"
    occ_path = TABLES / "S10_CYN_per_islet_delta_occupancy.csv"
    st_path = TABLES / "S10_CYN_delta_occupancy_statistics.csv"
    df = pd.read_csv(prob_path)
    occ = pd.read_csv(occ_path)
    st = pd.read_csv(st_path)
    color = BLUE
    post = "10G+CYN"
    ncols = 4
    order = df[["mouse", "islet"]].drop_duplicates().sort_values(["mouse", "islet"])
    islets = order["islet"].tolist()
    n = len(islets)
    nrows = int(np.ceil(n / ncols))
    assert n == 16 and len(df) == 84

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
        ax.set_ylim(0, 1.0)
        ax.set_yticks([0, 0.5, 1.0])
        ax.set_yticklabels(["0%", "50%", "100%"], fontsize=7.5)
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
    fig.suptitle("Per-islet wave-initiation-site distribution, 10G vs 10G+CYN",
                 fontsize=15, y=0.992)
    fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False,
               fontsize=13, bbox_to_anchor=(0.5, 0.004), handlelength=1.5,
               handleheight=0.9, columnspacing=2.0)
    fig.tight_layout(rect=[0, 0.035, 1, 0.965])

    OUT.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "svg"):
        fig.savefig(OUT / f"FigS10.{ext}", facecolor="white")
    fig.savefig(OUT / "FigS10.png", dpi=300, facecolor="white")
    plt.close(fig)

    ann = st.rename(columns={"n": "n_islets", "paired_p": "p_paired_t",
                             "wilcoxon_p": "p_wilcoxon", "sign_p": "p_sign"}).copy()
    ann["n_sites"] = int(len(df))
    ann["source_table"] = "Sfigure_10/results/tables/S10_CYN_delta_occupancy_statistics.csv"
    ann = ann[["panel", "drug", "metric", "cohort", "n_islets", "n_sites",
               "median_10G_pct", "median_drug_pct", "median_change_pp", "mean_change_pp",
               "up", "down", "same", "p_paired_t", "p_wilcoxon", "p_sign", "source_table"]]

    write_workbook(
        OUT / "FigS10_plot_data.xlsx",
        [prob_path, occ_path, st_path],
        [("site_probabilities_by_islet", df),
         ("delta_occupancy_by_islet", occ),
         ("annotation_values", ann)],
    )

    from PIL import Image

    wpx, hpx = Image.open(OUT / "FigS10.png").size
    print(f"rendered FigS10: {wpx}x{hpx} px; {n} islets; wrote plot-data workbook")


if __name__ == "__main__":
    main()
