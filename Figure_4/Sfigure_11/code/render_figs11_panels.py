r"""Render Figure S11 single panels (A: K-score, B: P_ori_auto) + plot-data workbooks.

Reads ONLY the current flat tables under ``Figure_4/Sfigure_11/results/tables/``:
    S11_Kscore_per_islet.csv
    S11_PoriAuto_per_islet_k5.csv
    S11_metric_statistics.csv
    S11_aux_per_islet.csv
    S11_aux_k_sensitivity_statistics.csv
    S11_manual_vs_auto_per_islet.csv
    S11_direction_concordance_by_islet.csv
and writes into ``Figure_4/Sfigure_11/results/panels/``:
    FigS11A/FigS11A.{pdf,png,svg} + FigS11A_plot_data.xlsx   automatic K-score (k = 5), GCG vs CYN
    FigS11B/FigS11B.{pdf,png,svg} + FigS11B_plot_data.xlsx   automatic P_ori_auto (k = 5, alpha = 0.05), GCG vs CYN

The panels are exploratory automatic readouts; manual Figure 4E/F remains the
primary result.  Current values:
    K-score    GCG P = 0.125 (0.125165), CYN P = 0.442 (0.441541)
    P_ori_auto GCG P = 0.054 (0.053926), CYN P = 0.295 (0.295424)

Panel letters are omitted (the filename identifies the panel; the composite adds
letters).  No data or result CSV is written.

Run from anywhere:
    python Figure_4/Sfigure_11/code/render_figs11_panels.py
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
SF = HERE.parent
FIG4 = SF.parent
TABLES = SF / "results" / "tables"
PANELS = SF / "results" / "panels"

GRAY = "#7f7f7f"
GREEN = "#2ca02c"
BLUE = "#1f77b4"
HDR_GREEN_BG = "#d3ecd8"
HDR_BLUE_BG = "#d2eaf4"
HDR_GREEN_TXT = "#008f3a"
HDR_BLUE_TXT = "#1d95c7"
DRUG_COLORS = {"GCG": GREEN, "CYN": BLUE}
HDR_BG = {"GCG": HDR_GREEN_BG, "CYN": HDR_BLUE_BG}
HDR_TXT = {"GCG": HDR_GREEN_TXT, "CYN": HDR_BLUE_TXT}
HDR_LABEL = {"GCG": "Glucagon", "CYN": "CYN"}
GENERATED = "2026-12-31"

plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 11,
    "axes.labelsize": 13,
    "xtick.labelsize": 12,
    "ytick.labelsize": 12,
    "axes.linewidth": 1.2,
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


def fmt_p(p: float) -> str:
    return "p < 0.001" if p < 0.001 else f"p = {p:.3f}"


def bracket(ax, x1, x2, y, tick=0.022, color="black", lw=1.1):
    ax.plot([x1, x1, x2, x2], [y - tick, y, y, y - tick], color=color, lw=lw,
            clip_on=False, zorder=6)


def paired_panel(ax, before, after, coh, ylim, p, p_y, pct_y=None, median_labels=False,
                 seed=7):
    before = np.asarray(before, float)
    after = np.asarray(after, float)
    col = DRUG_COLORS[coh]
    for pos, vals, c in ((0, before, GRAY), (1, after, col)):
        ax.boxplot(
            [vals], positions=[pos], widths=0.55, whis=(0, 100), showfliers=False,
            patch_artist=True, zorder=2,
            boxprops=dict(facecolor=c, edgecolor=c, alpha=0.25, linewidth=1.5),
            medianprops=dict(color=c, linewidth=2.4),
            whiskerprops=dict(color=c, linewidth=1.5),
            capprops=dict(color=c, linewidth=1.5),
        )
    rng = np.random.default_rng(seed)
    for a, b in zip(before, after):
        ax.plot([0, 1], [a, b], color="#9e9e9e", lw=1.0, alpha=0.45, zorder=1)
    for pos, vals, c in ((0, before, GRAY), (1, after, col)):
        x = pos + rng.uniform(-0.075, 0.075, size=len(vals))
        ax.scatter(x, vals, s=34, facecolor="white", edgecolor=c, linewidth=1.2, zorder=3)

    ax.set_xlim(-0.62, 1.62)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["10mM glucose",
                        "10mM glucose\n100 nM " + ("glucagon" if coh == "GCG" else "CYN")],
                       fontsize=12)
    ax.set_ylim(*ylim)
    ax.tick_params(direction="out", length=5, width=1.2, pad=5)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)

    bracket(ax, 0, 1, p_y)
    ax.text(0.5, p_y + 0.028, fmt_p(p), ha="center", va="bottom",
            fontsize=12, color="#111111")

    if pct_y is not None:
        for pos, vals in ((0, before), (1, after)):
            ax.text(pos, pct_y, f"{np.median(vals) * 100:.1f}%", ha="center",
                    va="bottom", fontsize=13)
    if median_labels:
        for pos, vals, c in ((0, before, GRAY), (1, after, col)):
            med = float(np.median(vals))
            ax.text(pos, med, f"{med:.3f}", ha="center", va="center", fontsize=8.8,
                    color=c, fontweight="bold", zorder=7,
                    bbox=dict(facecolor="white", edgecolor=c, alpha=0.92,
                              boxstyle="round,pad=0.18", linewidth=0.7))


def draw_header_bands(fig, axes):
    for ax, coh in zip(axes, ("GCG", "CYN")):
        ax.add_patch(Rectangle((0.0, 1.045), 1.0, 0.10, transform=ax.transAxes,
                               facecolor=HDR_BG[coh], edgecolor="none",
                               clip_on=False, zorder=0.5))
        ax.text(0.5, 1.095, HDR_LABEL[coh], transform=ax.transAxes, ha="center",
                va="center", fontsize=15.5, fontweight="bold", color=HDR_TXT[coh],
                clip_on=False, zorder=2)


def write_workbook(path: Path, description: str, panel: str, sheet_guide: str,
                   sources: list[Path], sheets: list[tuple[str, pd.DataFrame]]) -> None:
    readme = pd.DataFrame([
        ("description", description),
        ("figure", "Figure S11"),
        ("panel", panel),
        ("source_result_files", "; ".join(rel(s) for s in sources)),
        ("analysis_type", "plot-data workbook"),
        ("sheet_guide", sheet_guide),
        ("final_values_note", "Final fixed values; rebuilt from the canonical result tables in this package."),
        ("figure_status", "Rendered single-panel statistical figures are generated from these tables. "
                          "Final multi-panel composites are not included."),
        ("documentation", f"Sfigure_11/results/panels/{panel}/README.md"),
        ("generated", GENERATED),
    ], columns=["field", "value"])
    with pd.ExcelWriter(path, engine="openpyxl") as xw:
        readme.to_excel(xw, sheet_name="README", index=False)
        for name, df in sheets:
            df.to_excel(xw, sheet_name=name, index=False)


def save_panel(fig, stem: str, description: str, sheet_guide: str,
               sources: list[Path], sheets: list[tuple[str, pd.DataFrame]]) -> None:
    out = PANELS / stem
    out.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "svg"):
        fig.savefig(out / f"{stem}.{ext}", facecolor="white")
    fig.savefig(out / f"{stem}.png", dpi=300, facecolor="white")
    plt.close(fig)
    write_workbook(out / f"{stem}_plot_data.xlsx", description, stem, sheet_guide,
                   sources, sheets)
    from PIL import Image

    w, h = Image.open(out / f"{stem}.png").size
    print(f"  rendered {stem}: {w}x{h} px")


def main() -> None:
    kpath = TABLES / "S11_Kscore_per_islet.csv"
    ppath = TABLES / "S11_PoriAuto_per_islet_k5.csv"
    spath = TABLES / "S11_metric_statistics.csv"
    auxpath = TABLES / "S11_aux_per_islet.csv"
    k5statpath = TABLES / "S11_aux_k_sensitivity_statistics.csv"
    mvpath = TABLES / "S11_manual_vs_auto_per_islet.csv"
    dirpath = TABLES / "S11_direction_concordance_by_islet.csv"
    kdf = pd.read_csv(kpath)
    pdf = pd.read_csv(ppath)
    sdf = pd.read_csv(spath)
    aux = pd.read_csv(auxpath)
    k5stat = pd.read_csv(k5statpath)
    mv = pd.read_csv(mvpath)
    direction = pd.read_csv(dirpath)

    # slow-free wave counts from the per-islet K-score table (sanity check)
    wave_counts = {}
    for coh in ("GCG", "CYN"):
        g = kdf[kdf.cohort == coh]
        wave_counts[coh] = {
            "n_islets": int(len(g)),
            "n_waves_10G": int(g["n_10G"].sum()),
            "n_waves_drug": int(g["n_drug"].sum()),
            "n_waves_total": int(g["n_10G"].sum() + g["n_drug"].sum()),
        }
    assert wave_counts["GCG"]["n_waves_total"] == 1438
    assert wave_counts["CYN"]["n_waves_total"] == 1836

    # verify the two per-islet tables share exactly the same cohort/islet keys
    mk = kdf[["cohort", "islet"]].sort_values(["cohort", "islet"]).reset_index(drop=True)
    mp = pdf[["cohort", "islet"]].sort_values(["cohort", "islet"]).reset_index(drop=True)
    assert mk.equals(mp)

    wc = pd.DataFrame([
        dict(cohort=c, **wave_counts[c],
             source_table="Sfigure_11/results/tables/S11_Kscore_per_islet.csv (sum of n_10G and n_drug)")
        for c in ("GCG", "CYN")
    ])

    print("Rendering Figure S11 single panels from current slow-free tables ...")

    # ------------------------------------------------------------------ FigS11A K-score
    st_k = sdf[sdf.metric == "K-score"].set_index("cohort")
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 5.6), sharey=True)
    fig.subplots_adjust(left=0.085, right=0.985, bottom=0.155, top=0.755, wspace=0.22)
    ylim_k = (-0.22, 1.46)
    ann = {}
    for ax, coh in zip(axes, ("GCG", "CYN")):
        g = kdf[kdf.cohort == coh]
        x = g["K_10G"].to_numpy(float)
        y = g["K_drug"].to_numpy(float)
        st = st_k.loc[coh]
        assert len(g) == int(st["n"])
        assert np.isclose(np.median(x), float(st["median_10G"]), atol=1e-12)
        assert np.isclose(np.median(y), float(st["median_drug"]), atol=1e-12)
        top = float(max(x.max(), y.max()))
        p = float(st["paired_p"])
        paired_panel(ax, x, y, coh, ylim_k, p, top + 0.085, pct_y=None,
                     median_labels=False, seed=7 if coh == "GCG" else 8)
        ann[coh] = {
            "n": int(len(g)),
            "median_K_10G": float(np.median(x)),
            "median_K_drug": float(np.median(y)),
            "mean_K_10G": float(np.mean(x)),
            "mean_K_drug": float(np.mean(y)),
            "p_paired_t": p,
            "p_text": fmt_p(p),
            "p_wilcoxon": float(st["wilcoxon_p"]),
            "n_up": int((y > x).sum()),
            "n_down": int((y < x).sum()),
            "top_value": top,
        }
    axes[0].set_ylabel("K-score")
    axes[0].set_yticks(np.arange(0.0, 1.41, 0.2))
    axes[0].set_yticklabels([f"{v:.1f}" for v in np.arange(0.0, 1.41, 0.2)])
    draw_header_bands(fig, axes)
    fig.suptitle("K-Score, K = 5", x=0.5, y=0.975, fontsize=16.5)
    fig.text(0.5, 0.912,
             "Automatic readout · k = 5 · paired t-test · n = 23 / 16 islets",
             ha="center", va="center", fontsize=10.5, color="#4d4d4d")

    ann_k = sdf[sdf.metric == "K-score"].copy()
    ann_k["source_table"] = "results/tables/S11_metric_statistics.csv (metric == K-score)"
    save_panel(
        fig, "FigS11A",
        "Plot data for FigS11A: automatic K-score (k = 5), GCG vs CYN.",
        "Kscore_per_islet; annotation_values; direction_concordance_by_islet; wave_counts",
        [kpath, spath, dirpath],
        [("Kscore_per_islet", kdf), ("annotation_values", ann_k),
         ("direction_concordance_by_islet", direction), ("wave_counts", wc)],
    )

    # ------------------------------------------------------------------ FigS11B P_ori_auto
    st_p = sdf[sdf.metric == "P_ori_auto"].set_index("cohort")
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 5.6), sharey=True)
    fig.subplots_adjust(left=0.085, right=0.985, bottom=0.155, top=0.755, wspace=0.22)
    ylim_p = (0.0, 1.30)
    ann = {}
    for ax, coh in zip(axes, ("GCG", "CYN")):
        g = pdf[pdf.cohort == coh]
        x = g["Pori_10G"].to_numpy(float)
        y = g["Pori_drug"].to_numpy(float)
        st = st_p.loc[coh]
        assert len(g) == int(st["n"])
        assert np.isclose(np.median(x), float(st["median_10G"]), atol=1e-12)
        assert np.isclose(np.median(y), float(st["median_drug"]), atol=1e-12)
        p = float(st["paired_p"])
        paired_panel(ax, x, y, coh, ylim_p, p, 1.135, pct_y=1.03,
                     median_labels=True, seed=7 if coh == "GCG" else 8)
        ann[coh] = {
            "n": int(len(g)),
            "median_Pori_10G": float(np.median(x)),
            "median_Pori_drug": float(np.median(y)),
            "median_Pori_10G_pct": float(np.median(x) * 100),
            "median_Pori_drug_pct": float(np.median(y) * 100),
            "mean_Pori_10G": float(np.mean(x)),
            "mean_Pori_drug": float(np.mean(y)),
            "p_paired_t": p,
            "p_text": fmt_p(p),
            "p_wilcoxon": float(st["wilcoxon_p"]),
            "n_up": int((y > x).sum()),
            "n_down": int((y < x).sum()),
        }
    axes[0].set_ylabel("Wave fraction (%)")
    axes[0].set_yticks([0.0, 0.5, 1.0])
    axes[0].set_yticklabels(["0%", "50%", "100%"])
    draw_header_bands(fig, axes)
    fig.suptitle("Automatic δ-proximal wave fraction", x=0.5, y=0.975, fontsize=16.5)
    fig.text(0.5, 0.912,
             "P_ori_auto (k = 5, α = 0.05) · paired t-test · n = 23 / 16 islets",
             ha="center", va="center", fontsize=10.5, color="#4d4d4d")

    ann_p = sdf[sdf.metric == "P_ori_auto"].copy()
    k5m = k5stat[k5stat.k == 5][["cohort", "p_mouse", "mouse_change", "mouse_up"]].rename(
        columns={"p_mouse": "p_mouse_k5", "mouse_change": "mouse_change_k5",
                 "mouse_up": "mouse_up_k5"})
    ann_p = ann_p.merge(k5m, on="cohort", how="left")
    ann_p["source_table"] = ("S11_metric_statistics.csv (metric == P_ori_auto) + "
                             "S11_aux_k_sensitivity_statistics.csv (k == 5 mouse level)")
    save_panel(
        fig, "FigS11B",
        "Plot data for FigS11B: automatic P_ori_auto (k = 5, alpha = 0.05), GCG vs CYN.",
        "PoriAuto_per_islet_k5; PoriAuto_all_k_per_islet; manual_vs_auto_per_islet; annotation_values; wave_counts",
        [ppath, auxpath, mvpath, spath, k5statpath],
        [("PoriAuto_per_islet_k5", pdf), ("PoriAuto_all_k_per_islet", aux),
         ("manual_vs_auto_per_islet", mv), ("annotation_values", ann_p),
         ("wave_counts", wc)],
    )

    print("Done: FigS11A/B panels + plot-data workbooks under results/panels/.")


if __name__ == "__main__":
    main()
