r"""Render Figure 4 single panels (D, E, F) and their plot-data workbooks.

Reads ONLY the flat result tables under ``Figure_4/results/tables/`` and writes,
for each panel, into ``Figure_4/results/panels/<PanelID>/``:

    Fig4D.{pdf,png,svg} + Fig4D_plot_data.xlsx   representative Islet_1_3 initiation-region occupancy
    Fig4E.{pdf,png,svg} + Fig4E_plot_data.xlsx   GCG manual delta-associated WI-region occupancy (paired)
    Fig4F.{pdf,png,svg} + Fig4F_plot_data.xlsx   CYN manual delta-associated WI-region occupancy (paired)

Panel letters are intentionally omitted (the filename identifies the panel; the
composite adds letters).  Titles and annotation values follow the current final
tables.  Percentage medians are rounded half-up to one decimal (e.g. 71.25 ->
71.3), matching the composite.

Run from anywhere:
    python Figure_4/code/render_fig4_panels.py
"""
from __future__ import annotations

from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
FIG4 = HERE.parent
TABLES = FIG4 / "results" / "tables"
PANELS = FIG4 / "results" / "panels"
PKG = FIG4.parent

# ----------------------------------------------------------------------------- style
GREEN = "#2ca02c"
BLUE = "#1f77b4"
GRAY = "#7f7f7f"
HDR_GREEN_BG = "#d3ecd8"
HDR_BLUE_BG = "#d2eaf4"
HDR_GREEN_TXT = "#008f3a"
HDR_BLUE_TXT = "#1d95c7"
BAR_GREEN = "#1B993A"
BOX_GRAY = "#b2b2b2"

plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 11,
    "axes.labelsize": 12.5,
    "axes.titlesize": 13,
    "xtick.labelsize": 11.5,
    "ytick.labelsize": 11.5,
    "legend.fontsize": 11,
    "axes.linewidth": 1.25,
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
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
})

GENERATED = "2026-12-31"


# ----------------------------------------------------------------------------- helpers
def fmt_p(p: float) -> str:
    return "p < 0.001" if p < 0.001 else f"p = {p:.3f}"


def fmt_pct1(x: float) -> str:
    """Format a percentage with one decimal, rounding halves up (71.25 -> 71.3)."""
    return f"{Decimal(str(x)).quantize(Decimal('0.1'), rounding=ROUND_HALF_UP)}%"


def write_workbook(path: Path, description: str, figure: str, panel: str,
                   sheet_guide: str, sources: list[Path], sheets: list[tuple[str, pd.DataFrame]],
                   generated: str = GENERATED) -> None:
    """Write an Excel workbook with a README sheet followed by the plot-data sheets."""
    rel = lambda p: str(p.relative_to(FIG4)).replace("\\", "/")  # noqa: E731
    readme = pd.DataFrame([
        ("description", description),
        ("figure", figure),
        ("panel", panel),
        ("source_result_files", "; ".join(rel(s) for s in sources)),
        ("analysis_type", "plot-data workbook"),
        ("sheet_guide", sheet_guide),
        ("final_values_note", "Final fixed values; rebuilt from the canonical result tables in this package."),
        ("figure_status", "Rendered single-panel statistical figures are generated from these tables. "
                          "Final multi-panel composites are not included."),
        ("documentation", f"results/panels/{panel}/README.md"),
        ("generated", generated),
    ], columns=["field", "value"])
    with pd.ExcelWriter(path, engine="openpyxl") as xw:
        readme.to_excel(xw, sheet_name="README", index=False)
        for name, df in sheets:
            df.to_excel(xw, sheet_name=name, index=False)


def save_panel(fig, panel_id: str, description: str, sheet_guide: str,
               values: dict, sources: list[Path],
               sheets: list[tuple[str, pd.DataFrame]]) -> None:
    """Save one panel as PDF + PNG (300 dpi) + SVG + plot-data workbook."""
    out = PANELS / panel_id
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / f"{panel_id}.pdf", facecolor="white")
    fig.savefig(out / f"{panel_id}.svg", facecolor="white")
    fig.savefig(out / f"{panel_id}.png", dpi=300, facecolor="white")
    plt.close(fig)
    write_workbook(out / f"{panel_id}_plot_data.xlsx", description, "Figure 4", panel_id,
                   sheet_guide, sources, sheets)
    from PIL import Image

    w, h = Image.open(out / f"{panel_id}.png").size
    print(f"  rendered {panel_id}: {w}x{h} px -> {out}")


def header_band(fig, x0, y0, w, h, text, bg, fg, fontsize=13.5):
    fig.add_artist(Rectangle((x0, y0), w, h, transform=fig.transFigure,
                             facecolor=bg, edgecolor="none", zorder=0.5))
    fig.text(x0 + w / 2, y0 + h / 2, text, ha="center", va="center",
             fontsize=fontsize, fontweight="bold", color=fg, zorder=2)


def bracket(ax, x1, x2, y, tick=0.025, color="black", lw=1.1):
    ax.plot([x1, x1, x2, x2], [y - tick, y, y, y - tick], color=color, lw=lw,
            clip_on=False, zorder=5)


# ----------------------------------------------------------------------------- Fig4D
def render_4d() -> None:
    freq_path = TABLES / "fig4D_Islet_1_3_frequency.csv"
    summ_path = TABLES / "fig4D_Islet_1_3_summary.csv"
    df = pd.read_csv(freq_path)
    summ = pd.read_csv(summ_path)
    sites = df["site"].astype(int).to_numpy()
    before = df["fraction_10G"].to_numpy(float)
    after = df["fraction_10G_GCG"].to_numpy(float)
    d10 = float(summ.loc[summ.condition == "10G", "delta_associated_share"].iloc[0])
    ddrug = float(summ.loc[summ.condition == "10G+GCG", "delta_associated_share"].iloc[0])
    n10 = int(summ.loc[summ.condition == "10G", "n_classifiable"].iloc[0])
    ndrug = int(summ.loc[summ.condition == "10G+GCG", "n_classifiable"].iloc[0])

    fig, ax = plt.subplots(figsize=(5.9, 4.7))
    fig.subplots_adjust(left=0.145, right=0.965, bottom=0.175, top=0.79)
    xpos = np.arange(len(sites), dtype=float)
    w = 0.40
    ax.bar(xpos - w / 2, before, w, color="#7f7f7f", edgecolor="none",
           label="10mM glucose", zorder=2)
    ax.bar(xpos + w / 2, after, w, color=BAR_GREEN, edgecolor="none",
           label="glucagon", zorder=2)

    ax.set_xticks(xpos)
    ax.set_xticklabels([str(s) for s in sites])
    ax.set_xlim(-0.55, len(sites) - 0.45)
    ax.set_ylim(0, 0.57)
    ax.set_yticks([0, 0.5])
    ax.set_yticklabels(["0%", "50%"])
    ax.set_xlabel("Initiation region")
    ax.set_ylabel("Wave fraction")
    ax.tick_params(direction="out", length=4.5, width=1.2, pad=5)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)

    leg = ax.legend(loc="upper right", bbox_to_anchor=(0.99, 0.99), frameon=False,
                    handlelength=1.25, handleheight=0.95, labelspacing=0.55,
                    borderaxespad=0.2, handletextpad=0.6)
    for txt, col in zip(leg.get_texts(), ["#595959", BAR_GREEN]):
        txt.set_color(col)

    fig.suptitle("Initiation-region occupancy", x=0.56, y=0.975, fontsize=14.5)
    fig.text(0.56, 0.905,
             "Representative Islet_1_3 · 10G vs 10G + 100 nM GCG",
             ha="center", va="center", fontsize=10.5, color="#333333")
    fig.text(0.56, 0.862,
             f"δ-associated origin share: {d10 * 100:.1f}% → {ddrug * 100:.1f}% "
             f"(descriptive; no inferential test)",
             ha="center", va="center", fontsize=10.0, color="#4d4d4d")

    ann = summ.copy()
    ann["source_table"] = "results/tables/fig4D_Islet_1_3_summary.csv"
    values = {
        "n_classifiable_10G": n10,
        "n_classifiable_10G_GCG": ndrug,
        "delta_associated_share_10G": d10,
        "delta_associated_share_10G_GCG": ddrug,
        "delta_associated_share_text": f"{d10 * 100:.1f}% -> {ddrug * 100:.1f}%",
        "site_fractions_10G": {int(s): float(v) for s, v in zip(sites, before)},
        "site_fractions_10G_GCG": {int(s): float(v) for s, v in zip(sites, after)},
        "inferential_test": None,
        "note": "representative islet only; descriptive, no test",
    }
    print(f"  Fig4D values: n={n10}/{ndrug}, delta share {values['delta_associated_share_text']}")
    save_panel(
        fig, "Fig4D",
        "Plot data for Figure 4D: representative Islet_1_3 wave-initiation-site frequency, 10G vs 10G+GCG (descriptive).",
        "site_frequency; annotation_values",
        values, [freq_path, summ_path],
        [("site_frequency", df), ("annotation_values", ann)],
    )


# ----------------------------------------------------------------------------- Fig4E / Fig4F
def render_manual_paired(drug: str, seed: int) -> None:
    per_path = TABLES / "fig4E_F_manual_per_islet.csv"
    msum_path = TABLES / "fig4E_F_manual_mouse_summary.csv"
    st_path = TABLES / "fig4E_F_manual_statistics.csv"
    per = pd.read_csv(per_path)
    msum = pd.read_csv(msum_path)
    st_all = pd.read_csv(st_path)
    g = per[(per["drug"] == drug) & (per["included"] == True)].copy()  # noqa: E712
    st = st_all[(st_all["analysis"] == "islet_primary") & (st_all["drug"] == drug)].iloc[0]
    x = g["10G_delta_fraction"].to_numpy(float)
    y = g["drug_delta_fraction"].to_numpy(float)
    n = len(g)
    mice = int(g["mouse"].nunique())
    med10, meddrug = float(np.median(x)), float(np.median(y))
    p = float(st["paired_p"])
    p_w = float(st["wilcoxon_p"])
    assert n == int(st["n"])
    assert np.isclose(med10, float(st["median_10G"]), atol=1e-12)
    assert np.isclose(meddrug, float(st["median_drug"]), atol=1e-12)
    assert np.isclose(med10 * 100, float(st["median_10G_pct"]), atol=1e-9)

    is_gcg = drug == "GCG"
    base = GREEN if is_gcg else BLUE
    hdr_bg = HDR_GREEN_BG if is_gcg else HDR_BLUE_BG
    hdr_txt = HDR_GREEN_TXT if is_gcg else HDR_BLUE_TXT
    header = "Glucagon" if is_gcg else "CYN"
    post_label = "10G + 100 nM glucagon" if is_gcg else "10G + 100 nM CYN"
    xlab_drug = "10mM glucose\n100 nM glucagon" if is_gcg else "10mM glucose\n100 nM CYN"

    fig, ax = plt.subplots(figsize=(4.35, 5.1))
    fig.subplots_adjust(left=0.215, right=0.97, bottom=0.165, top=0.81)

    bp = ax.boxplot(
        [x, y], positions=[1, 2], widths=0.58, patch_artist=True, showfliers=False,
        whis=1.5, capwidths=0.34,
        medianprops=dict(color="black", lw=2.7),
        whiskerprops=dict(color="black", lw=1.5),
        capprops=dict(color="black", lw=1.5),
        boxprops=dict(linewidth=1.3),
        zorder=2,
    )
    bp["boxes"][0].set_facecolor(BOX_GRAY)
    bp["boxes"][0].set_edgecolor("#a6a6a6")
    bp["boxes"][1].set_facecolor(base)
    bp["boxes"][1].set_alpha(0.35)
    bp["boxes"][1].set_edgecolor(base)
    bp["boxes"][1].set_linewidth(1.4)

    rng = np.random.default_rng(seed)
    j1 = rng.uniform(-0.095, 0.095, n)
    j2 = rng.uniform(-0.095, 0.095, n)
    for a, b, u, v in zip(x, y, j1, j2):
        ax.plot([1 + u, 2 + v], [a, b], color="#b3b3b3", lw=1.05, alpha=0.9, zorder=1)
    ax.scatter(1 + j1, x, s=44, facecolor=GRAY, edgecolor="black", linewidth=0.8, zorder=3)
    ax.scatter(2 + j2, y, s=44, facecolor=base, edgecolor="black", linewidth=0.8, zorder=3)

    ax.set_xlim(0.38, 2.62)
    ax.set_ylim(0, 1.20)
    ax.set_xticks([1, 2])
    ax.set_xticklabels(["10mM glucose", xlab_drug])
    ax.set_yticks([0, 0.5, 1.0])
    ax.set_yticklabels(["0%", "50%", "100%"])
    ax.set_ylabel("fraction of waves")
    ax.tick_params(direction="out", length=4.5, width=1.2, pad=5)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)

    # group medians above the data, bracket + paired-t P above the 100% tick
    ax.text(1, 1.045, fmt_pct1(med10 * 100), ha="center", va="bottom", fontsize=13)
    ax.text(2, 1.045, fmt_pct1(meddrug * 100), ha="center", va="bottom", fontsize=13)
    bracket(ax, 1, 2, 1.115, tick=0.018)
    ax.text(1.5, 1.128, fmt_p(p), ha="center", va="bottom", fontsize=11.5)

    header_band(fig, 0.105, 0.945, 0.86, 0.052, header, hdr_bg, hdr_txt, fontsize=14)
    fig.text(0.55, 0.900, "δ-associated WI region occupancy", ha="center", va="center",
             fontsize=13)
    fig.text(0.55, 0.860, f"n = {n} islets / {mice} mice", ha="center", va="center",
             fontsize=10.5, color="#4d4d4d")

    values = {
        "n_islets": n,
        "n_mice": mice,
        "median_10G": med10,
        "median_drug": meddrug,
        "median_10G_text": fmt_pct1(med10 * 100),
        "median_drug_text": fmt_pct1(meddrug * 100),
        "p_paired_t": p,
        "p_text": fmt_p(p),
        "p_wilcoxon": p_w,
        "n_up": int((y > x).sum()),
        "n_down": int((y < x).sum()),
        "n_same": int((y == x).sum()),
        "post_label": post_label,
        "note": "within-islet paired t-test on 1/n-weighted delta-associated origin occupancy",
    }
    print(f"  Fig4{'E' if is_gcg else 'F'} values: n={n} islets/{mice} mice, "
          f"median {values['median_10G_text']} -> {values['median_drug_text']}, {fmt_p(p)}")

    ann = st_all[(st_all["drug"] == drug) &
                 (st_all["analysis"].isin(["islet_primary", "mouse_mean_primary"]))].copy()
    ann = ann.rename(columns={"analysis": "level", "paired_p": "p_paired_t",
                              "wilcoxon_p": "p_wilcoxon"})
    ann = ann[["level", "drug", "n", "median_10G_pct", "median_drug_pct",
               "median_change_pp", "mean_change_pp", "up", "down", "same",
               "p_paired_t", "p_wilcoxon"]]
    ann["source_table"] = "results/tables/fig4E_F_manual_statistics.csv (islet_primary, mouse_mean_primary)"
    wb_per = per[per["drug"] == drug].copy()
    wb_m = msum[msum["drug"] == drug].copy()

    pid = "Fig4E" if is_gcg else "Fig4F"
    save_panel(
        fig, pid,
        f"Plot data for {pid}: {drug} 1/n-weighted delta-associated WI-region occupancy, 10G vs 10G+{drug}.",
        "per_islet_paired; mouse_summary; annotation_values",
        values, [per_path, msum_path, st_path],
        [("per_islet_paired", wb_per), ("mouse_summary", wb_m), ("annotation_values", ann)],
    )


def main() -> None:
    print("Rendering Figure 4 single panels (Fig4D, Fig4E, Fig4F) ...")
    render_4d()
    render_manual_paired("GCG", seed=0)
    render_manual_paired("CYN", seed=1)
    print("Done: panels + plot-data workbooks under results/panels/.")


if __name__ == "__main__":
    main()
