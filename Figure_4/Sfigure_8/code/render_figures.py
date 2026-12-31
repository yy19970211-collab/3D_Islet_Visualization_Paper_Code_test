"""Render Fig. 4C and Fig. S8C-E from the S8 analysis tables (+ plot-data workbooks).

Reads only the flat result tables in ``Sfigure_8/results/tables/`` and writes:

    Figure_4/results/panels/Fig4C/Fig4C.{pdf,png,svg,.._plot_data.xlsx}
    Figure_4/Sfigure_8/results/panels/FigS8C/FigS8C.{pdf,png,svg,.._plot_data.xlsx}
    Figure_4/Sfigure_8/results/panels/FigS8D/FigS8D.{pdf,png,svg,.._plot_data.xlsx}
    Figure_4/Sfigure_8/results/panels/FigS8E/FigS8E.{pdf,png,svg,.._plot_data.xlsx}

The annotations follow the manuscript values; the final rendered panels show
only the final paired n, never intermediate/excluded-cell details.

Plot-data workbooks are rebuilt from the current result tables:
``deltaT_per_cell``, ``period_by_condition_cell``, ``condition_medians`` and
``annotation_values``.  The pipeline processes only the 10G and drug windows,
so 3G rows and the rate-period column are not part of these workbooks.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

from s8_config import (
    CONDITIONS,
    FIG4_PANELS_DIR,
    PANELS_DIR,
    RESULTS_DIR,
    ROOT,
)

GENERATED = "2026-12-31"

# ----------------------------------------------------------------- style
GREEN = "#2ca02c"
BOX_GRAY = "#b2b2b2"
HDR_GREEN_BG = "#d3ecd8"
HDR_BLUE_BG = "#d2eaf4"
HDR_GREEN_TXT = "#008f3a"
HDR_BLUE_TXT = "#1d95c7"
NOTE_RED = "#e71f19"
GREEN_BOX = "#3d9261"
BLUE_BOX = "#4d98b7"

plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 11,
    "axes.labelsize": 12.5,
    "axes.titlesize": 13,
    "xtick.labelsize": 12,
    "ytick.labelsize": 12,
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


def fmt_p(p: float) -> str:
    return "p < 0.001" if p < 0.001 else f"p = {p:.3f}"


def box_caps(values: np.ndarray) -> tuple[float, float]:
    v = np.asarray(values, float)
    q1, q3 = np.percentile(v, [25, 75])
    iqr = q3 - q1
    inside = v[(v >= q1 - 1.5 * iqr) & (v <= q3 + 1.5 * iqr)]
    return float(inside.min()), float(inside.max())


def header_band(fig, x0, y0, w, h, text, bg, fg, fontsize=14.5):
    fig.add_artist(Rectangle((x0, y0), w, h, transform=fig.transFigure,
                             facecolor=bg, edgecolor="none", zorder=0.5))
    fig.text(x0 + w / 2, y0 + h / 2, text, ha="center", va="center",
             fontsize=fontsize, fontweight="bold", color=fg, zorder=2)


# ----------------------------------------------------------------- plot-data helpers
def pkg_rel(p: Path) -> str:
    """Path relative to Simplified_Code_SI (keeps Figure_4/... in the workbook)."""
    return str(p.relative_to(ROOT.parent.parent)).replace("\\", "/")


def readme_frame(*, description: str, figure: str, panel: str, sources: list[Path],
                 sheet_guide: str, documentation: str) -> pd.DataFrame:
    return pd.DataFrame([
        ("description", description),
        ("figure", figure),
        ("panel", panel),
        ("source_result_files", "; ".join(pkg_rel(s) for s in sources)),
        ("analysis_type", "plot-data workbook"),
        ("sheet_guide", sheet_guide),
        ("final_values_note", "Final fixed values; rebuilt from the canonical result tables in this package."),
        ("figure_status", "Rendered single-panel statistical figures are generated from these tables. "
                          "Final multi-panel composites are not included."),
        ("notes", "Only the 10G and drug windows are processed; 3G and the rate-period "
                  "readout are not part of the current analysis."),
        ("documentation", documentation),
        ("generated", GENERATED),
    ], columns=["field", "value"])


def write_workbook(path: Path, readme: pd.DataFrame,
                   sheets: list[tuple[str, pd.DataFrame]]) -> None:
    with pd.ExcelWriter(path, engine="openpyxl") as xw:
        readme.to_excel(xw, sheet_name="README", index=False)
        for name, df in sheets:
            df.to_excel(xw, sheet_name=name, index=False)


def condition_medians(cells: pd.DataFrame, drug_phase: str, with_dataset: bool) -> pd.DataFrame:
    """Median/q25/q75 period and peak-count summary for the 10G and drug windows."""
    rows = []
    for cond, pcol, ncol in (("10G", "period_10G_s", "npeaks_10G"),
                             (drug_phase, "period_drug_s", "npeaks_drug")):
        v = cells[pcol].to_numpy(float)
        nn = v[np.isfinite(v)]
        q25, q75 = (np.percentile(nn, [25, 75]) if len(nn) else (np.nan, np.nan))
        npk = cells[ncol].to_numpy(float)
        row = dict(condition=cond, n=int(len(cells)), n_nonmissing_peak=int(len(nn)),
                   median_peak_s=float(np.median(nn)), q25_peak_s=float(q25),
                   q75_peak_s=float(q75), median_peak_min=float(np.median(nn)) / 60.0,
                   median_npeaks=float(np.median(npk)),
                   n_cells_ge2_peaks=int((npk >= 2).sum()))
        if with_dataset:
            row = dict(dataset=cells["dataset"].iloc[0], **row)
        rows.append(row)
    return pd.DataFrame(rows)


def period_long(cells: pd.DataFrame, drug_phase: str) -> pd.DataFrame:
    rows = []
    for r in cells.itertuples():
        rows.append(dict(cell=int(r.cell), phase="10G", npeaks=int(r.npeaks_10G),
                         peak_median_sec=float(r.period_10G_s),
                         peak_median_min=float(r.period_10G_s) / 60.0))
        rows.append(dict(cell=int(r.cell), phase=drug_phase, npeaks=int(r.npeaks_drug),
                         peak_median_sec=float(r.period_drug_s),
                         peak_median_min=float(r.period_drug_s) / 60.0))
    return pd.DataFrame(rows)


def annotation_row(panel: str, cfg: dict, st: pd.Series, inc: pd.Series,
                   cell: pd.DataFrame) -> pd.DataFrame:
    """Single-row annotation values table (current primary statistics + inclusion counts)."""
    n_total = int(inc["n_recorded_delta_cells"])
    kept = [c for c in range(1, n_total + 1) if c not in cfg["manual_qc_excluded"]]
    primary = set(int(c) for c in cell["cell"])
    dropped = [c for c in kept if c not in primary]
    row = dict(
        panel=panel, dataset=cfg["label"], n_paired=int(st["n"]),
        median_10G_s=float(st["median_10G_s"]), median_10G_min=float(st["median_10G_min"]),
        median_drug_s=float(st["median_drug_s"]), median_drug_min=float(st["median_drug_min"]),
        median_diff_s=float(st["median_diff_s"]), median_diff_min=float(st["median_diff_min"]),
        median_pct_change=float(st["median_pct_change"]),
        group_median_diff_s=float(st["group_median_diff_s"]),
        group_median_pct=float(st["group_median_pct"]),
        p_wilcoxon=float(st["wilcoxon_p"]), p_paired_t=float(st["paired_t_p"]),
        W=float(st["W"]), n_shorter=int(st["n_shorter"]), n_longer=int(st["n_longer"]),
        dropped_cells=", ".join(map(str, dropped)),
        n_kept_cells=int(inc["n_after_manual_qc"]), n_total_cells=n_total,
        source_table="S8_primary_statistics.csv; S8_inclusion_counts.csv",
    )
    return pd.DataFrame([row])


def save_panel(fig, panel_id: str, out_dir: Path, readme: pd.DataFrame,
               sheets: list[tuple[str, pd.DataFrame]]) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_dir / f"{panel_id}.pdf", facecolor="white")
    fig.savefig(out_dir / f"{panel_id}.svg", facecolor="white")
    fig.savefig(out_dir / f"{panel_id}.png", dpi=300, facecolor="white")
    plt.close(fig)
    write_workbook(out_dir / f"{panel_id}_plot_data.xlsx", readme, sheets)
    print(f"  rendered {panel_id}")


# ----------------------------------------------------------------- Fig. 4C
def render_fig4c(cfg: dict, cell: pd.DataFrame, st: pd.Series, inc: pd.Series) -> None:
    t = cell[cell["dataset"] == cfg["label"]].copy()
    x = t["period_10G_s"].to_numpy(float) / 60.0
    y = t["period_drug_s"].to_numpy(float) / 60.0
    n = len(t)
    med10 = float(np.median(x))
    meddrug = float(np.median(y))
    p = float(st["wilcoxon_p"])
    assert n == int(st["n"]) == 203
    assert np.isclose(med10, float(st["median_10G_min"]), atol=1e-12)
    assert np.isclose(meddrug, float(st["median_drug_min"]), atol=1e-12)
    _, cap10 = box_caps(x)
    _, capdrug = box_caps(y)

    fig, ax = plt.subplots(figsize=(4.9, 5.0))
    fig.subplots_adjust(left=0.205, right=0.965, bottom=0.235, top=0.835)
    bp = ax.boxplot(
        [x, y], positions=[1, 2], widths=0.58, patch_artist=True, showfliers=False,
        whis=1.5, capwidths=0.34,
        medianprops=dict(color="black", lw=2.3),
        whiskerprops=dict(color="black", lw=1.5),
        capprops=dict(color="black", lw=1.5),
        boxprops=dict(linewidth=1.5, edgecolor="black"),
        zorder=2,
    )
    for patch, face in zip(bp["boxes"], [BOX_GRAY, GREEN]):
        patch.set_facecolor(face)
        patch.set_edgecolor("black")
        patch.set_linewidth(1.5)

    ax.text(1, cap10 + 0.065, f"{med10:.2f} min", ha="center", va="bottom", fontsize=11.5)
    ax.text(2, capdrug + 0.065, f"{meddrug:.2f} min", ha="center", va="bottom", fontsize=11.5)
    ax.text(1.5, 2.52, fmt_p(p), ha="center", va="center", fontsize=12)

    ax.set_xlim(0.36, 2.64)
    ax.set_ylim(0, 3.2)
    ax.set_xticks([1, 2])
    ax.set_xticklabels(["10mM glucose", "10mM glucose\n100 nM glucagon"])
    ax.set_yticks([0, 1, 2, 3])
    ax.set_ylabel("Median inter-peak interval (min)")
    ax.tick_params(direction="out", length=4.5, width=1.2, pad=5)
    for s in ax.spines.values():
        s.set_linewidth(1.3)

    fig.suptitle("Firing period of dispersed δ cell", x=0.56, y=0.975, fontsize=14.5)
    fig.text(0.56, 0.905, "100 nM glucagon · n = 203 paired cells", ha="center",
             va="center", fontsize=10.5, color="#4d4d4d")

    ann = annotation_row("Fig4C", cfg, st, inc, t)
    print(f"  Fig4C values: n={n}, median {med10:.3f} -> {meddrug:.3f} min, {fmt_p(p)}")
    readme = readme_frame(
        description="Plot data for Figure 4C: firing period of dispersed δ cell, 100 nM GCG (n = 203 paired cells).",
        figure="Figure 4", panel="Fig4C",
        sources=[RESULTS_DIR / "S8_primary_cell_table_100nM_GCG.csv",
                 RESULTS_DIR / "S8_primary_statistics.csv",
                 RESULTS_DIR / "S8_inclusion_counts.csv"],
        sheet_guide="cell_periods; condition_medians; deltaT_per_cell_100nM_GCG; annotation_values",
        documentation="Figure_4/results/panels/Fig4C/README.md",
    )
    save_panel(
        fig, "Fig4C", FIG4_PANELS_DIR / "Fig4C", readme,
        [("cell_periods", period_long(t, cfg["drug_phase"])),
         ("condition_medians", condition_medians(t, cfg["drug_phase"], with_dataset=False)),
         ("deltaT_per_cell_100nM_GCG", t.reset_index(drop=True)),
         ("annotation_values", ann)],
    )


S8_PANELS = [
    dict(
        panel_id="FigS8C", dataset="100 nM GCG",
        header="100 nM Glucagon",
        formula=r"$\mathrm{T}_{100\ \mathrm{nM\ GCG}} - \mathrm{T}_{10G}$",
        base=GREEN_BOX, hdr_bg=HDR_GREEN_BG, hdr_fg=HDR_GREEN_TXT,
        side_annot=False,
    ),
    dict(
        panel_id="FigS8D", dataset="100 nM CYN",
        header="100 nM CYN",
        formula=r"$\mathrm{T}_{100\ \mathrm{nM\ CYN}} - \mathrm{T}_{10G}$",
        base=BLUE_BOX, hdr_bg=HDR_BLUE_BG, hdr_fg=HDR_BLUE_TXT,
        side_annot=True,
    ),
    dict(
        panel_id="FigS8E", dataset="1 uM GCG",
        header="1 µM Glucagon",
        formula=r"$\mathrm{T}_{1\ \mathrm{\mu M\ GCG}} - \mathrm{T}_{10G}$",
        base=GREEN_BOX, hdr_bg=HDR_GREEN_BG, hdr_fg=HDR_GREEN_TXT,
        side_annot=False,
    ),
]


def render_s8(cfg: dict, cells: pd.DataFrame, stats: pd.DataFrame,
              inc: pd.Series, cond_cfg: dict) -> None:
    d = cells[cells["dataset"] == cfg["dataset"]].copy()
    v = d["delta_min"].to_numpy(float)
    st = stats[stats["dataset"] == cfg["dataset"]].iloc[0]
    n = len(v)
    med = float(st["median_diff_min"])
    pct = float(st["median_pct_change"])
    p = float(st["wilcoxon_p"])
    assert n == int(st["n"])
    assert np.isclose(np.median(v), med, atol=1e-12)
    assert np.isclose(
        np.median(100.0 * (d["period_drug_s"] - d["period_10G_s"]) / d["period_10G_s"]),
        pct, atol=1e-9,
    )
    _, cap_hi = box_caps(v)

    fig, ax = plt.subplots(figsize=(4.35, 5.4))
    fig.subplots_adjust(left=0.195, right=0.965, bottom=0.075, top=0.665)

    ax.boxplot(
        [v], positions=[0], widths=0.55, patch_artist=True, showfliers=False,
        whis=1.5, capwidths=0.34,
        boxprops=dict(facecolor=cfg["base"], edgecolor="#1f1f1f", linewidth=1.15),
        medianprops=dict(color="black", lw=2.1),
        whiskerprops=dict(color="black", lw=1.5),
        capprops=dict(color="black", lw=1.5),
        zorder=2,
    )
    ax.axhline(0, color="#7f7f7f", ls=(0, (4, 3)), lw=1.0, zorder=0)

    if cfg["side_annot"]:
        ax.set_xlim(-0.62, 0.98)
        ax.text(0.20, 2.18, fmt_p(p), ha="left", va="center", fontsize=12.5)
        ax.text(0.20, 1.72, f"{pct:+.1f}%", ha="left", va="center", fontsize=12.5)
    else:
        ax.set_xlim(-0.62, 0.62)
        ax.text(0.0, cap_hi + 0.25, f"{pct:+.1f}%", ha="center", va="center", fontsize=12.5)
        ax.text(0.0, cap_hi + 0.68, fmt_p(p), ha="center", va="center", fontsize=12.5)

    ax.set_ylim(-2.6, 3.4)
    ax.set_yticks([-2, 0, 2])
    ax.set_xticks([])
    ax.set_ylabel("Change in period (min)")
    ax.tick_params(direction="out", length=4.5, width=1.2, pad=5)
    for s in ax.spines.values():
        s.set_linewidth(1.3)

    fig.text(0.535, 0.962, "ΔT < 0 indicates faster oscillation", ha="center", va="center",
             fontsize=12.5, color=NOTE_RED)
    header_band(fig, 0.065, 0.875, 0.87, 0.056, cfg["header"],
                cfg["hdr_bg"], cfg["hdr_fg"], fontsize=14.5)
    fig.text(0.535, 0.812, cfg["formula"], ha="center", va="center", fontsize=15)
    fig.text(0.535, 0.757, f"Median: {med:+.2f} min", ha="center", va="center", fontsize=13.5)
    fig.text(0.535, 0.706, f"n = {n} paired cells", ha="center", va="center",
             fontsize=10.5, color="#4d4d4d")

    ann = annotation_row(cfg["panel_id"], cond_cfg, st, inc, d)
    print(f"  {cfg['panel_id']} values: n={n}, median {med:+.3f} min ({pct:+.1f}%), {fmt_p(p)}")
    readme = readme_frame(
        description=f"Plot data for {cfg['panel_id']}: {cfg['header']} — change in period (drug − 10G), n = {n} paired cells.",
        figure="Figure S8", panel=cfg["panel_id"],
        sources=[RESULTS_DIR / "S8_primary_cell_table_all_conditions.csv",
                 RESULTS_DIR / "S8_primary_statistics.csv",
                 RESULTS_DIR / "S8_inclusion_counts.csv"],
        sheet_guide="deltaT_per_cell; period_by_condition_cell; condition_medians; annotation_values",
        documentation=f"Sfigure_8/results/panels/{cfg['panel_id']}/README.md",
    )
    save_panel(
        fig, cfg["panel_id"], PANELS_DIR / cfg["panel_id"], readme,
        [("deltaT_per_cell", d.reset_index(drop=True)),
         ("period_by_condition_cell", period_long(d, cond_cfg["drug_phase"])),
         ("condition_medians", condition_medians(d, cond_cfg["drug_phase"], with_dataset=True)),
         ("annotation_values", ann)],
    )


def main() -> None:
    cells = pd.read_csv(RESULTS_DIR / "S8_primary_cell_table_all_conditions.csv")
    stats = pd.read_csv(RESULTS_DIR / "S8_primary_statistics.csv")
    counts = pd.read_csv(RESULTS_DIR / "S8_inclusion_counts.csv")
    by_label = {c["label"]: c for c in CONDITIONS}

    print("Rendering Fig. 4C and Fig. S8C-E from results/tables/ ...")
    gc_cfg = by_label["100 nM GCG"]
    render_fig4c(gc_cfg, cells, stats[stats["dataset"] == "100 nM GCG"].iloc[0],
                 counts[counts["dataset"] == "100 nM GCG"].iloc[0])
    for cfg in S8_PANELS:
        render_s8(cfg, cells, stats, counts[counts["dataset"] == cfg["dataset"]].iloc[0],
                  by_label[cfg["dataset"]])
    print("Done: panels + plot-data workbooks written.")


if __name__ == "__main__":
    main()
