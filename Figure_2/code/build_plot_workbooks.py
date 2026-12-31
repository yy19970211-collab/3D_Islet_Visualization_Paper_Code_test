#!/usr/bin/env python3
"""Rebuild the six ``*_plot_data.xlsx`` plotting workbooks from results/tables.

Each workbook contains a short ``README`` key/value sheet plus the data sheets
that mirror the recomputed tables in the flat ``results/tables/`` folders:

  Fig2C   per_islet_weighted_pct, boxplot_summary, plotted_labels_brackets
  Fig2D   islet_scores_k5, islet_differences_k5, sample_manifest,
          plotted_labels_brackets
  FigS3B  plotted_values, bracket_annotations
  FigS4B  per_islet_weighted_pct, boxplot_summary, plotted_labels_brackets
  FigS4D  islet_scores_k1to10, islet_differences_k1to10, islet_scores_k5,
          sample_manifest, plotted_p_labels_k1to10
  FigS5   per_islet_weighted_pct, boxplot_summary, plotted_labels_brackets

Data sheets are read directly from the tables or derived from them (median
labels, bracket P values, iteration counts), so every value is regenerated.
Run from the package root::

    python Figure_2/code/build_plot_workbooks.py
    python Figure_2/code/build_plot_workbooks.py --only Fig2C Fig2D
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve()
FIG2 = HERE.parents[1]
MAIN = FIG2 / "results" / "tables"
S3 = FIG2 / "Sfigure_3" / "results" / "tables"
S4 = FIG2 / "Sfigure_4" / "results" / "tables"
S5 = FIG2 / "Sfigure_5" / "results" / "tables"

PANEL_PATHS = {
    "Fig2C": FIG2 / "results" / "panels" / "Fig2C",
    "Fig2D": FIG2 / "results" / "panels" / "Fig2D",
    "FigS3B": FIG2 / "Sfigure_3" / "results" / "panels" / "FigS3B",
    "FigS4B": FIG2 / "Sfigure_4" / "results" / "panels" / "FigS4B",
    "FigS4D": FIG2 / "Sfigure_4" / "results" / "panels" / "FigS4D",
    "FigS5": FIG2 / "Sfigure_5" / "results" / "panels" / "FigS5",
}
META = {
    "Fig2C": ("Figure_2", "C", "Wave initiation from δ cells and FACs (weighted manual composition, all 40 islets)"),
    "Fig2D": ("Figure_2", "D", "K-score across δ cells, FACs and α cells (k = 5, fast-only, 22 islets)"),
    "FigS3B": ("Figure_S3", "B", "Signal correlation (ROI-mean; Tdt & IF-SST; Tdt & IF-GCG; IF-SST & IF-GCG)"),
    "FigS4B": ("Figure_S4", "B", "Wave initiation across FACs and δ cells, post-hoc IF 22 islets (weighted)"),
    "FigS4D": ("Figure_S4", "D", "Robustness of kNN proximity analysis across k = 1–10 (fast-only events)"),
    "FigS5": ("Figure_S5", "S5", "Weighted four-category origin-weight decomposition (all 40 annotated islets)"),
}


def read(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, encoding="utf-8-sig")


def pct_label(v: float) -> str:
    return f"{v:.2f}%"


def p_label_2c(p: float) -> str:
    return "P < 0.001" if p < 1e-3 else f"P = {p:.4f}"


def p_label_2d(p: float) -> str:
    return "P < 0.001" if p < 1e-3 else f"P = {p:.3f}"


def p_label_s5(p: float) -> str:
    if p < 1e-3:
        text = f"P = {p:.1e}"
    elif p < 0.01:
        text = f"P = {p:.4f}"
    else:
        text = f"P = {p:.2g}"
    return text + (" (n.s.)" if p >= 0.05 else "")


def p_label_s4d(p: float) -> str:
    return f"P = {p:.2e}"


def labels_brackets(rows: list[dict]) -> pd.DataFrame:
    cols = ["item_type", "group_or_comparison", "value_type", "value",
            "suggested_label", "source_table", "note"]
    return pd.DataFrame(rows, columns=cols)


def write_workbook(panel: str, sheets: dict[str, pd.DataFrame], sources: list[str]) -> Path:
    figure, letter, title = META[panel]
    readme = [
        ("panel_id", panel),
        ("figure", figure),
        ("panel", letter),
        ("panel_title", title),
        ("workbook_type", "plotting data"),
        ("description", f"Plotting data workbook for {panel}: {title}."),
        ("source_tables", "; ".join(sources)),
        ("generated_by", "Figure_2/code/build_plot_workbooks.py"),
        ("verification", "Data sheets are rebuilt from results/tables and checked numerically by code/verify_package.py."),
    ]
    out = PANEL_PATHS[panel] / f"{panel}_plot_data.xlsx"
    out.parent.mkdir(parents=True, exist_ok=True)
    with pd.ExcelWriter(out, engine="openpyxl") as xw:
        pd.DataFrame(readme).to_excel(xw, sheet_name="README", index=False, header=False)
        for name, df in sheets.items():
            df.to_excel(xw, sheet_name=name[:31], index=False)
    return out


# --------------------------------------------------------------------------- #
# Fig2C
# --------------------------------------------------------------------------- #
def build_fig2c() -> Path:
    per = read(MAIN / "Fig2C_weighted_per_islet_all40.csv")
    summ = read(MAIN / "Fig2C_weighted_boxplot_summary_all40.csv").set_index("metric")
    fam = read(MAIN / "Fig2C_family_check.csv").set_index("comparison")
    pw = read(MAIN / "Fig2C_weighted_pairwise_tests.csv")
    pw = pw[pw["set"] == "all40"].set_index("comparison")
    box_src = "Figure_2/results/tables/Fig2C_weighted_boxplot_summary_all40.csv"
    fam_src = "Figure_2/results/tables/Fig2C_family_check.csv"
    rows = []
    for metric, name, note in [
        ("delta", "δ-associated (δCs)", "Final median (label printed above the δ box)"),
        ("fac", "FAC-associated (FACs)", "Final median"),
        ("neither", "Neither (Others)", "Final median"),
    ]:
        v = float(summ.loc[metric, "median"])
        rows.append(dict(item_type="box_median", group_or_comparison=name,
                         value_type="percent median", value=v,
                         suggested_label=pct_label(v), source_table=box_src, note=note))
    for comp, name in [
        ("delta_w_vs_fac_w", "δ-associated vs FAC-associated"),
        ("delta_w_vs_neither_w", "δ-associated vs neither"),
        ("fac_w_vs_neither_w", "FAC-associated vs neither (Others)"),
    ]:
        p = float(fam.loc[comp, "p_holm"])
        raw = float(fam.loc[comp, "p_raw"])
        r = pw.loc[comp]
        note = (f"Paired two-sided t-test across 40 islets; direction "
                f"{int(r['pos'])}/{int(r['neg'])}/{int(r['ties'])}; raw P = {raw:.3g} "
                "(Fig2C_weighted_pairwise_tests.csv).")
        rows.append(dict(item_type="pairwise_bracket", group_or_comparison=name,
                         value_type="p-value", value=p,
                         suggested_label=p_label_2c(p), source_table=fam_src, note=note))
    return write_workbook("Fig2C", {
        "per_islet_weighted_pct": per,
        "boxplot_summary": read(MAIN / "Fig2C_weighted_boxplot_summary_all40.csv"),
        "plotted_labels_brackets": labels_brackets(rows),
    }, [box_src, fam_src])


# --------------------------------------------------------------------------- #
# Fig2D
# --------------------------------------------------------------------------- #
def build_fig2d() -> Path:
    scores = read(MAIN / "Fig2D_Kscore_k5_islet_scores.csv")
    stats = read(MAIN / "Fig2D_Kscore_k5_statistics.csv")
    iso = stats[stats["level"] == "islet"].set_index("comparison")
    fam = read(MAIN / "Fig2D_family_check.csv").set_index("comparison")
    stat_src = "Figure_2/results/tables/Fig2D_Kscore_k5_statistics.csv"
    fam_src = "Figure_2/results/tables/Fig2D_family_check.csv"
    rows = []
    for name, comp, col, note in [
        ("δ cells (delta, double-positive)", "delta_vs_alpha", "median_A",
         "Median from k5_statistics; optional annotation (final Fig2D does not currently print medians)."),
        ("FACs (frc)", "delta_vs_frc", "median_B",
         "Median from k5_statistics; optional annotation (final Fig2D does not currently print medians)."),
        ("α cells (alpha)", "delta_vs_alpha", "median_B",
         "Median from k5_statistics; optional annotation (final Fig2D does not currently print medians)."),
    ]:
        v = float(iso.loc[comp, col])
        rows.append(dict(item_type="box_median", group_or_comparison=name,
                         value_type="K-score median", value=v,
                         suggested_label=f"{v:.4f}", source_table=stat_src, note=note))
    for comp, name in [
        ("delta_vs_alpha", "δ vs α (K(δ)−K(α))"),
        ("delta_vs_frc", "δ vs FAC (K(δ)−K(FAC))"),
        ("frc_vs_alpha", "FAC vs α (K(FAC)−K(α))"),
    ]:
        p = float(fam.loc[comp, "p_holm"])
        raw = float(fam.loc[comp, "p_raw"])
        r = iso.loc[comp]
        note = (f"Paired two-sided t-test across 22 islets; direction "
                f"{int(r['A_gt_B'])}/{int(r['A_lt_B'])}/{int(r['ties'])}; raw P = {raw:.6g} "
                "(Fig2D_Kscore_k5_statistics.csv). FAC targets include δ cells (not independent).")
        rows.append(dict(item_type="pairwise_bracket", group_or_comparison=name,
                         value_type="p-value", value=p,
                         suggested_label=p_label_2d(p), source_table=fam_src, note=note))
    return write_workbook("Fig2D", {
        "islet_scores_k5": scores,
        "islet_differences_k5": read(MAIN / "Fig2D_Kscore_k5_differences.csv"),
        "sample_manifest": read(MAIN / "Fig2D_Kscore_sample_manifest.csv"),
        "plotted_labels_brackets": labels_brackets(rows),
    }, [stat_src, fam_src])


# --------------------------------------------------------------------------- #
# FigS3B
# --------------------------------------------------------------------------- #
def build_figs3b() -> Path:
    values = read(S3 / "S3B_signal_correlation_plotted_values.csv")
    brackets = read(S3 / "S3B_signal_correlation_brackets.csv")
    src = "Figure_2/Sfigure_3/results/tables/S3B_signal_correlation_plotted_values.csv"
    bsrc = "Figure_2/Sfigure_3/results/tables/S3B_signal_correlation_brackets.csv"
    return write_workbook("FigS3B", {
        "plotted_values": values,
        "bracket_annotations": brackets,
    }, [src, bsrc, "Figure_2/Sfigure_3/results/tables/overlap_correlation.xlsx"])


# --------------------------------------------------------------------------- #
# FigS4B
# --------------------------------------------------------------------------- #
def build_figs4b() -> Path:
    per = read(S4 / "FigS4B_weighted_per_islet_if22.csv")
    summ = read(S4 / "FigS4B_weighted_boxplot_summary_if22.csv").set_index("metric")
    pw = read(S4 / "FigS4B_weighted_pairwise_tests.csv").set_index("comparison")
    mouse = read(S4 / "FigS4B_weighted_mouse_level_tests.csv").set_index("comparison")
    box_src = "Sfigure_4/results/tables/FigS4B_weighted_boxplot_summary_if22.csv"
    pw_src = "Sfigure_4/results/tables/FigS4B_weighted_pairwise_tests.csv"
    rows = []
    for metric, name in [
        ("delta", "δ-associated (δCs)"),
        ("fac", "FAC-associated (FACs)"),
        ("neither", "Neither (Others)"),
    ]:
        v = float(summ.loc[metric, "median"])
        rows.append(dict(item_type="box_median", group_or_comparison=name,
                         value_type="percent median", value=v,
                         suggested_label=pct_label(v), source_table=box_src, note="Final median"))
    for comp, name in [
        ("delta_w_vs_fac_w", "δ-associated vs FAC-associated"),
        ("delta_w_vs_neither_w", "δ-associated vs neither"),
        ("fac_w_vs_neither_w", "FAC-associated vs neither (Others)"),
    ]:
        r = pw.loc[comp]
        p = float(r["p_t"])
        label = "P < 0.001" if p < 1e-3 else f"P = {p:.3f}" + (" (n.s.)" if p >= 0.05 else "")
        note = (f"Paired two-sided t-test across 22 islets; direction "
                f"{int(r['pos'])}/{int(r['neg'])}/{int(r['ties'])}; exact P = {p:.3g}")
        if p >= 0.05:
            mt = mouse.loc[comp]
            note += (f"; Wilcoxon {float(r['p_wilcoxon']):.3g}; "
                     f"mouse-level {float(mt['p_t']):.3g}; n.s.")
        note += "."
        rows.append(dict(item_type="pairwise_bracket", group_or_comparison=name,
                         value_type="p-value", value=p, suggested_label=label,
                         source_table=pw_src, note=note))
    return write_workbook("FigS4B", {
        "per_islet_weighted_pct": per,
        "boxplot_summary": read(S4 / "FigS4B_weighted_boxplot_summary_if22.csv"),
        "plotted_labels_brackets": labels_brackets(rows),
    }, [box_src, pw_src])


# --------------------------------------------------------------------------- #
# FigS4D
# --------------------------------------------------------------------------- #
def build_figs4d() -> Path:
    stats = read(S4 / "FigS4_Kscore_k1to10_statistics.csv")
    iso = stats[stats["level"] == "islet"]
    src = "Sfigure_4/results/tables/FigS4_Kscore_k1to10_statistics.csv"
    rows = []
    for k in range(1, 11):
        for comp, name in [("delta_vs_alpha", "K(δ)−K(α)"), ("delta_vs_frc", "K(δ)−K(FAC)")]:
            r = iso[(iso["k"] == k) & (iso["comparison"] == comp)].iloc[0]
            p = float(r["paired_p"])
            note = (f"Paired two-sided t-test across 22 islets; direction "
                    f"{int(r['A_gt_B'])}/{int(r['A_lt_B'])}/{int(r['ties'])}; "
                    f"exact P = {p:.2e}; Wilcoxon {float(r['wilcoxon_p']):.2e}.")
            rows.append({
                "k": k, "comparison": name, "value_type": "p-value", "value": p,
                "suggested_label": p_label_s4d(p), "n_pos": int(r["A_gt_B"]),
                "n": int(r["n"]), "source_table": src, "note": note,
            })
    ann = pd.DataFrame(rows)
    return write_workbook("FigS4D", {
        "islet_scores_k1to10": read(S4 / "FigS4_Kscore_k1to10_islet_scores.csv"),
        "islet_differences_k1to10": read(S4 / "FigS4_Kscore_k1to10_differences.csv"),
        "islet_scores_k5": read(S4 / "FigS4_Kscore_k5_islet_scores.csv"),
        "sample_manifest": read(S4 / "FigS4_Kscore_sample_manifest.csv"),
        "plotted_p_labels_k1to10": ann,
    }, [src])


# --------------------------------------------------------------------------- #
# FigS5
# --------------------------------------------------------------------------- #
def build_figs5() -> Path:
    per = read(S5 / "FigS5_weighted_per_islet_all40.csv")
    summ = read(S5 / "FigS5_weighted_boxplot_summary_all40.csv").set_index("metric")
    fam = read(S5 / "FigS5_family_check.csv").set_index("comparison")
    pw = read(S5 / "FigS5_weighted_pairwise_tests.csv").set_index("comparison")
    add = read(S5 / "FigS5_weighted_additivity_check.csv").set_index("check")
    box_src = "Sfigure_5/results/tables/FigS5_weighted_boxplot_summary_all40.csv"
    fam_src = "Sfigure_5/results/tables/FigS5_family_check.csv"
    add_src = "Sfigure_5/results/tables/FigS5_weighted_additivity_check.csv"
    rows = []
    for metric, name, note in [
        ("delta_only", "δ-only", "Final median"),
        ("fac_only", "FAC-only", "Final median (0.00%)"),
        ("both", "Both", "Final median"),
        ("neither", "Neither", "Final median"),
    ]:
        v = float(summ.loc[metric, "median"])
        rows.append(dict(item_type="box_median", group_or_comparison=name,
                         value_type="percent median", value=v,
                         suggested_label=pct_label(v), source_table=box_src, note=note))
    for comp, name in [
        ("delta_only_vs_fac_only", "δ-only vs FAC-only"),
        ("delta_only_vs_both", "δ-only vs Both"),
        ("delta_only_vs_neither", "δ-only vs Neither"),
        ("fac_only_vs_both", "FAC-only vs Both"),
        ("fac_only_vs_neither", "FAC-only vs Neither"),
        ("both_vs_neither", "Both vs Neither"),
    ]:
        p = float(fam.loc[comp, "p_holm"])
        raw = float(fam.loc[comp, "p_raw"])
        r = pw.loc[comp]
        note = (f"Paired two-sided t-test across 40 islets; direction "
                f"{int(r['a_gt_b'])}/{int(r['a_lt_b'])}/{int(r['ties'])}; "
                f"raw P = {raw:.4g} (FigS5_weighted_pairwise_tests.csv).")
        rows.append(dict(item_type="pairwise_bracket", group_or_comparison=name,
                         value_type="p-value", value=p,
                         suggested_label=p_label_s5(p), source_table=fam_src, note=note))
    med_sum = float(sum(summ.loc[m, "median"] for m in ("delta_only", "fac_only", "both", "neither")))
    maxdev = float(add.loc["max_abs_per_islet_sum_minus_100", "value"])
    rows.append(dict(
        item_type="footnote", group_or_comparison="Additivity / median non-additivity",
        value_type="sum of medians", value=med_sum,
        suggested_label=f"Sum of medians = {med_sum:.2f}", source_table=add_src,
        note=(f"Medians are independent and need not sum to 100; per-islet four categories "
              f"sum to 100% (max abs deviation {maxdev:.1e}); means sum to 100.00. "
              "Add this footnote to the panel.")))
    rows.append(dict(
        item_type="definition", group_or_comparison="Both", value_type="text", value="",
        suggested_label="Both = weight on shared δ–FAC (δFRCs) sites", source_table=add_src,
        note=("Define 'Both' as δ–FAC shared-site origin weight; it is not the binary "
              "any-origin reference 'Both' wave class.")))
    return write_workbook("FigS5", {
        "per_islet_weighted_pct": per,
        "boxplot_summary": read(S5 / "FigS5_weighted_boxplot_summary_all40.csv"),
        "plotted_labels_brackets": labels_brackets(rows),
    }, [box_src, fam_src, add_src])


BUILDERS = {
    "Fig2C": build_fig2c, "Fig2D": build_fig2d, "FigS3B": build_figs3b,
    "FigS4B": build_figs4b, "FigS4D": build_figs4d,
    "FigS5": build_figs5,
}


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--only", nargs="+", choices=list(BUILDERS), default=None,
        help="Build only the selected workbook(s); default: all six.")
    args = parser.parse_args(argv)
    todo = args.only or list(BUILDERS)
    for panel in todo:
        print("wrote", BUILDERS[panel]().relative_to(FIG2))
    print("Plot-data workbooks rebuilt:", ", ".join(todo))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
