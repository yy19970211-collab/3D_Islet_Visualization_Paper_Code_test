#!/usr/bin/env python3
"""Verify the Figure 2 / S3B / S4 / S5 outputs of Simplified_Code_SI.

Read-only checks:
  1. every expected statistical table and panel deliverable exists;
  2. key published values match the recomputed tables;
  3. every shipped plotting workbook (``*_plot_data.xlsx``) agrees numerically
     with the recomputed tables in ``results/tables/``;
  4. input inventory: 22 K-score islets x 5 files, 42 minimal raw_data files,
     466 S3B raw ROI-mean CSVs + manifest, shared manual label tables.

Usage:
    python Figure_2/code/verify_package.py            # verify everything
    python Figure_2/code/verify_package.py --set S3B  # verify one subset
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
FIG2 = HERE.parents[1]
MAIN = FIG2 / "results" / "tables"
S3 = FIG2 / "Sfigure_3" / "results" / "tables"
S4 = FIG2 / "Sfigure_4" / "results" / "tables"
S5 = FIG2 / "Sfigure_5" / "results" / "tables"

MAIN_TABLES = [
    "Fig2C_weighted_boxplot_summary_all40.csv", "Fig2C_weighted_per_islet_all40.csv",
    "Fig2C_wave_weight_diagnostic.csv", "Fig2C_weighted_group_summary.csv",
    "Fig2C_weighted_mouse_level_tests.csv", "Fig2C_weighted_mouse_level_values.csv",
    "Fig2C_weighted_pairwise_tests.csv", "Fig2C_family_check.csv",
    "Fig2D_Kscore_k5_islet_scores.csv", "Fig2D_Kscore_k5_differences.csv",
    "Fig2D_Kscore_sample_manifest.csv", "Fig2D_Kscore_k5_statistics.csv",
    "Fig2D_Kscore_self_kept_k5_statistics.csv", "Fig2D_family_check.csv",
    "fig2_radial_all_k_islet_scores.csv", "fig2_radial_fast_input_manifest.csv",
    "fig2_radial_k5_summary.csv", "fig2_radial_sample_manifest.csv",
    "fig2_radial_self_kept_k5_scores.csv", "fig2_radial_self_kept_k5_statistics.csv",
    "fig2_radial_statistics.csv",
]
S3_TABLES = [
    "overlap_correlation.xlsx", "S3B_per_islet_correlations.csv",
    "S3B_raw_calculation_qc.csv", "S3B_raw_frame_audit.csv",
    "S3B_raw_calculation_summary.json", "S3B_signal_correlation_plotted_values.csv",
    "S3B_signal_correlation_brackets.csv",
]
S4_TABLES = [
    "FigS4B_weighted_per_islet_if22.csv", "FigS4B_weighted_boxplot_summary_if22.csv",
    "FigS4B_weighted_group_summary.csv", "FigS4B_weighted_pairwise_tests.csv",
    "FigS4B_weighted_mouse_level_tests.csv", "FigS4B_weighted_mouse_level_values.csv",
    "FigS4_Kscore_k1to10_islet_scores.csv", "FigS4_Kscore_k1to10_differences.csv",
    "FigS4_Kscore_k5_islet_scores.csv", "FigS4_Kscore_sample_manifest.csv",
    "FigS4_Kscore_k1to10_statistics.csv", "FigS4_Kscore_k5_statistics.csv",
    "FigS4_Kscore_self_kept_k5_statistics.csv",
]
S5_TABLES = [
    "FigS5_weighted_per_islet_all40.csv", "FigS5_weighted_boxplot_summary_all40.csv",
    "FigS5_weighted_group_summary.csv", "FigS5_weighted_pairwise_tests.csv",
    "FigS5_family_check.csv", "FigS5_weighted_additivity_check.csv",
]

PANELS = {
    "Fig2C": FIG2 / "results" / "panels" / "Fig2C",
    "Fig2D": FIG2 / "results" / "panels" / "Fig2D",
    "FigS3B": FIG2 / "Sfigure_3" / "results" / "panels" / "FigS3B",
    "FigS4B": FIG2 / "Sfigure_4" / "results" / "panels" / "FigS4B",
    "FigS4D": FIG2 / "Sfigure_4" / "results" / "panels" / "FigS4D",
    "FigS5": FIG2 / "Sfigure_5" / "results" / "panels" / "FigS5",
}
SETS = {
    "main": {"tables": (MAIN, MAIN_TABLES), "panels": ["Fig2C", "Fig2D"]},
    "S3B": {"tables": (S3, S3_TABLES), "panels": ["FigS3B"]},
    "S4": {"tables": (S4, S4_TABLES), "panels": ["FigS4B", "FigS4D"]},
    "S5": {"tables": (S5, S5_TABLES), "panels": ["FigS5"]},
}
WORKBOOK_SHEETS = {
    "Fig2C": [("per_islet_weighted_pct", MAIN / "Fig2C_weighted_per_islet_all40.csv"),
              ("boxplot_summary", MAIN / "Fig2C_weighted_boxplot_summary_all40.csv")],
    "Fig2D": [("islet_scores_k5", MAIN / "Fig2D_Kscore_k5_islet_scores.csv"),
              ("islet_differences_k5", MAIN / "Fig2D_Kscore_k5_differences.csv"),
              ("sample_manifest", MAIN / "Fig2D_Kscore_sample_manifest.csv")],
    "FigS3B": [("plotted_values", S3 / "S3B_signal_correlation_plotted_values.csv"),
               ("bracket_annotations", S3 / "S3B_signal_correlation_brackets.csv")],
    "FigS4B": [("per_islet_weighted_pct", S4 / "FigS4B_weighted_per_islet_if22.csv"),
               ("boxplot_summary", S4 / "FigS4B_weighted_boxplot_summary_if22.csv")],
    "FigS4D": [("islet_scores_k1to10", S4 / "FigS4_Kscore_k1to10_islet_scores.csv"),
               ("islet_differences_k1to10", S4 / "FigS4_Kscore_k1to10_differences.csv"),
               ("islet_scores_k5", S4 / "FigS4_Kscore_k5_islet_scores.csv"),
               ("sample_manifest", S4 / "FigS4_Kscore_sample_manifest.csv")],
    "FigS5": [("per_islet_weighted_pct", S5 / "FigS5_weighted_per_islet_all40.csv"),
              ("boxplot_summary", S5 / "FigS5_weighted_boxplot_summary_all40.csv")],
}

# Free-text provenance columns whose wording/paths may differ between the
# shipped plotting workbooks and the flat-table layout.  Documentation only;
# all identifiers and numeric/statistical columns are compared.
PROVENANCE_TEXT_COLUMNS = {"source_file", "source_table", "source_note", "note",
                           "annotation", "test_note"}

errors: list[str] = []


def check(cond: bool, msg: str) -> None:
    if not cond:
        errors.append(msg)


def check_files(todo: str) -> None:
    sets = ["main", "S3B", "S4", "S5"] if todo == "all" else [todo]
    n_tables = n_panels = 0
    for name in sets:
        table_dir, tables = SETS[name]["tables"]
        for f in tables:
            check((table_dir / f).is_file(), f"missing table: {table_dir / f}")
            n_tables += 1
        for panel in SETS[name]["panels"]:
            pdir = PANELS[panel]
            for f in (f"{panel}.pdf", f"{panel}.png", f"{panel}.svg",
                      f"{panel}_plot_data.xlsx", "README.md"):
                check((pdir / f).is_file(), f"missing panel file: {pdir / f}")
                if f != "README.md":
                    n_panels += 1
            for f in pdir.glob("*_statistics.xlsx"):
                errors.append(f"forbidden statistics workbook: {f}")
    print(f"[files] checked {n_tables} tables and {n_panels} panel files for set={todo}")


def check_inputs() -> None:
    d = FIG2 / "data" / "Figure_2D" / "data"
    need = ["posi.mat", "wave_origins_rlt.mat", "delta_cells.csv", "alpha_cells.csv", "frc_cells.csv"]
    islets = [p for b in ("CYN", "GCG") for p in sorted((d / b).iterdir()) if p.is_dir()]
    check(len(islets) == 22, f"expected 22 K-score islets, found {len(islets)}")
    for p in islets:
        for f in need:
            check((p / f).is_file(), f"missing K-score input: {p / f}")
    nraw = sum(1 for p in (FIG2 / "data" / "raw_data").rglob("*") if p.is_file())
    check(nraw == 42, f"expected 42 raw_data files, found {nraw}")
    raw = FIG2 / "data" / "S3B" / "S3B_measured_intensities"
    csvs = [p for p in raw.rglob("*.csv") if p.name != "S3B_measured_intensities_manifest.csv"]
    check(len(csvs) == 466, f"expected 466 S3B raw CSVs, found {len(csvs)}")
    check((raw / "S3B_measured_intensities_manifest.csv").is_file(), "missing S3B raw manifest")
    manual = FIG2.parent / "manual_labels" / "derived"
    for f in ("wave_events.csv", "site_identity.csv"):
        check((manual / f).is_file(), f"missing shared manual label table: {manual / f}")
    print(f"[inputs] 22 K-score islets ({len(islets) * len(need)} files), {nraw} raw_data files, "
          f"{len(csvs)} S3B raw CSVs, shared manual labels")


def check_workbooks() -> None:
    for panel, sheets in WORKBOOK_SHEETS.items():
        wb = PANELS[panel] / f"{panel}_plot_data.xlsx"
        if not wb.is_file():
            continue
        for sheet, csv_path in sheets:
            if not csv_path.is_file():
                continue
            try:
                w = pd.read_excel(wb, sheet_name=sheet)
            except Exception as exc:  # pragma: no cover
                errors.append(f"{wb.name}: cannot read sheet {sheet}: {exc}")
                continue
            t = pd.read_csv(csv_path, encoding="utf-8-sig")
            check(len(w) == len(t), f"{wb.name}!{sheet}: {len(w)} rows vs {len(t)} rows in {csv_path.name}")
            common = [c for c in t.columns if c in w.columns]
            check(len(common) >= max(1, len(t.columns) - 4), f"{wb.name}!{sheet}: too few shared columns {common}")
            for col in common:
                if pd.api.types.is_numeric_dtype(t[col]) and pd.api.types.is_numeric_dtype(w[col]):
                    ok = np.allclose(w[col].to_numpy(float), t[col].to_numpy(float), rtol=0, atol=1e-9, equal_nan=True)
                    check(ok, f"{wb.name}!{sheet}:{col} differs from {csv_path.name}")
                elif col in PROVENANCE_TEXT_COLUMNS:
                    continue
                else:
                    ok = list(w[col].astype(str)) == list(t[col].astype(str))
                    check(ok, f"{wb.name}!{sheet}:{col} labels differ from {csv_path.name}")
        print(f"[workbooks] {wb.name}: checked {len(sheets)} data sheet(s)")


def check_annotations() -> None:
    """Check the plotted-label / bracket annotation sheets against the tables."""
    def sheet(panel: str, name: str):
        p = PANELS[panel] / f"{panel}_plot_data.xlsx"
        if not p.is_file():
            return None
        try:
            return pd.read_excel(p, sheet_name=name)
        except Exception:
            return None

    # Fig2C
    a = sheet("Fig2C", "plotted_labels_brackets")
    if a is not None and (MAIN / "Fig2C_weighted_boxplot_summary_all40.csv").is_file():
        summ = pd.read_csv(MAIN / "Fig2C_weighted_boxplot_summary_all40.csv").set_index("metric")
        fam = pd.read_csv(MAIN / "Fig2C_family_check.csv").set_index("comparison")
        box = a[a["item_type"] == "box_median"]
        par = a[a["item_type"] == "pairwise_bracket"]
        meds = summ.loc[["delta", "fac", "neither"], "median"].to_numpy(float)
        check(len(box) == 3 and len(par) == 3, "Fig2C annotation rows differ")
        check(np.allclose(box["value"].to_numpy(float), meds, rtol=0, atol=1e-9), "Fig2C box annotation values differ")
        check(list(box["suggested_label"]) == [f"{v:.2f}%" for v in meds], "Fig2C box annotation labels differ")
        check(np.allclose(par["value"].to_numpy(float),
                          fam.loc[["delta_w_vs_fac_w", "delta_w_vs_neither_w", "fac_w_vs_neither_w"], "p_holm"].to_numpy(float),
                          rtol=0, atol=1e-12), "Fig2C bracket annotation values differ")
    # Fig2D
    a = sheet("Fig2D", "plotted_labels_brackets")
    if a is not None and (MAIN / "Fig2D_Kscore_k5_statistics.csv").is_file():
        fam = pd.read_csv(MAIN / "Fig2D_family_check.csv").set_index("comparison")
        box = a[a["item_type"] == "box_median"]
        par = a[a["item_type"] == "pairwise_bracket"]
        check(len(box) == 3 and len(par) == 3, "Fig2D annotation rows differ")
        check(np.allclose(box["value"].to_numpy(float),
                          [0.3678642074122911, 0.3075620393934438, 0.2080159577285934], rtol=0, atol=1e-9),
              "Fig2D box annotation values differ")
        check(np.allclose(par["value"].to_numpy(float),
                          fam.loc[["delta_vs_alpha", "delta_vs_frc", "frc_vs_alpha"], "p_holm"].to_numpy(float),
                          rtol=0, atol=1e-12), "Fig2D bracket annotation values differ")
    # FigS4B
    a = sheet("FigS4B", "plotted_labels_brackets")
    if a is not None and (S4 / "FigS4B_weighted_boxplot_summary_if22.csv").is_file():
        summ = pd.read_csv(S4 / "FigS4B_weighted_boxplot_summary_if22.csv").set_index("metric")
        pw = pd.read_csv(S4 / "FigS4B_weighted_pairwise_tests.csv").set_index("comparison")
        box = a[a["item_type"] == "box_median"]
        par = a[a["item_type"] == "pairwise_bracket"]
        meds = summ.loc[["delta", "fac", "neither"], "median"].to_numpy(float)
        check(len(box) == 3 and len(par) == 3, "FigS4B annotation rows differ")
        check(np.allclose(box["value"].to_numpy(float), meds, rtol=0, atol=1e-9), "FigS4B box annotation values differ")
        check(np.allclose(par["value"].to_numpy(float),
                          pw.loc[["delta_w_vs_fac_w", "delta_w_vs_neither_w", "fac_w_vs_neither_w"], "p_t"].to_numpy(float),
                          rtol=0, atol=1e-12), "FigS4B bracket annotation values differ")
    # FigS4D
    a = sheet("FigS4D", "plotted_p_labels_k1to10")
    if a is not None and (S4 / "FigS4_Kscore_k1to10_statistics.csv").is_file():
        st = pd.read_csv(S4 / "FigS4_Kscore_k1to10_statistics.csv")
        iso = st[st["level"] == "islet"]
        exp = []
        for k in range(1, 11):
            for comp in ("delta_vs_alpha", "delta_vs_frc"):
                exp.append(float(iso[(iso["k"] == k) & (iso["comparison"] == comp)]["paired_p"].iloc[0]))
        check(len(a) == 20 and np.allclose(a["value"].to_numpy(float), exp, rtol=0, atol=1e-15),
              "FigS4D P-label annotation values differ")
    # FigS5
    a = sheet("FigS5", "plotted_labels_brackets")
    if a is not None and (S5 / "FigS5_weighted_boxplot_summary_all40.csv").is_file():
        summ = pd.read_csv(S5 / "FigS5_weighted_boxplot_summary_all40.csv").set_index("metric")
        fam = pd.read_csv(S5 / "FigS5_family_check.csv").set_index("comparison")
        box = a[a["item_type"] == "box_median"]
        par = a[a["item_type"] == "pairwise_bracket"]
        meds = summ.loc[["delta_only", "fac_only", "both", "neither"], "median"].to_numpy(float)
        check(len(box) == 4 and len(par) == 6, "FigS5 annotation rows differ")
        check(np.allclose(box["value"].to_numpy(float), meds, rtol=0, atol=1e-9), "FigS5 box annotation values differ")
        comps = ["delta_only_vs_fac_only", "delta_only_vs_both", "delta_only_vs_neither",
                 "fac_only_vs_both", "fac_only_vs_neither", "both_vs_neither"]
        check(np.allclose(par["value"].to_numpy(float), fam.loc[comps, "p_holm"].to_numpy(float),
                          rtol=0, atol=1e-12), "FigS5 bracket annotation values differ")
        fn = a[a["item_type"] == "footnote"]
        check(len(fn) == 1 and np.isclose(float(fn["value"].iloc[0]), float(np.sum(meds)), rtol=0, atol=1e-9),
              "FigS5 median-sum footnote differs")
    print("[annotations] plotted labels / bracket P values checked against tables")


def check_key_values(todo: str) -> None:
    sets = ["main", "S3B", "S4", "S5"] if todo == "all" else [todo]
    if "main" in sets:
        per = pd.read_csv(MAIN / "Fig2C_weighted_per_islet_all40.csv")
        check(len(per) == 40 and int(per["n_waves"].sum()) == 1572, "Fig2C: expected 40 islets / 1572 waves")
        check(int((per["drug"] == "GCG").sum()) == 23 and int((per["drug"] == "CYN").sum()) == 17,
              "Fig2C: expected 23 / 17 islets per batch")
        summ = pd.read_csv(MAIN / "Fig2C_weighted_boxplot_summary_all40.csv").set_index("metric")
        check(np.allclose(summ.loc[["delta", "fac", "neither"], "median"],
                          [76.74656261612783, 28.09343434343435, 18.82352941176471]), "Fig2C medians differ")
        fc = pd.read_csv(MAIN / "Fig2C_family_check.csv").set_index("comparison")
        check(np.isclose(fc.loc["fac_w_vs_neither_w", "p_holm"], 0.03416507, atol=1e-7), "Fig2C FAC-vs-neither Holm P differs")
        scores = pd.read_csv(MAIN / "Fig2D_Kscore_k5_islet_scores.csv")
        check(len(scores) == 22 and int(scores["n_events"].sum()) == 963, "Fig2D: expected 22 islets / 963 events")
        check(np.allclose(scores[["delta", "frc", "alpha"]].median(),
                          [0.3678642074122911, 0.3075620393934438, 0.2080159577285934]), "Fig2D medians differ")
        fam = pd.read_csv(MAIN / "Fig2D_family_check.csv").set_index("comparison")
        check(np.allclose(fam.loc[["delta_vs_alpha", "delta_vs_frc", "frc_vs_alpha"], "p_holm"],
                          [0.00014187116238231813, 0.0015437650453189503, 0.019580941840916424]), "Fig2D Holm P values differ")
        man = pd.read_csv(MAIN / "fig2_radial_fast_input_manifest.csv")
        check(len(man) == 22 and int(man["n_rows"].sum()) == 971
              and int(man["n_slow_removed"].sum()) == 75 and int(man["n_nonempty"].sum()) == 963,
              "fast-input manifest totals differ (971 rows / 75 slow / 963 nonempty)")
    if "S3B" in sets:
        m = pd.read_excel(S3 / "overlap_correlation.xlsx", header=None).to_numpy(float)
        check(m.shape == (3, 22), "S3B matrix shape != (3, 22)")
        check(np.allclose(np.median(m, axis=1), [0.810993, 0.237215, 0.321619], atol=1e-5), "S3B medians differ")
        qc = pd.read_csv(S3 / "S3B_raw_calculation_qc.csv")
        check(len(qc) == 22 and int(qc["n_used"].sum()) == 432 and int(qc["n_dropped"].sum()) == 34,
              "S3B QC: expected 22 islets / 432 used / 34 dropped z-planes")
    if "S4" in sets:
        per = pd.read_csv(S4 / "FigS4B_weighted_per_islet_if22.csv")
        check(len(per) == 22 and int(per["n_waves"].sum()) == 955, "FigS4B: expected 22 islets / 955 waves")
        pw = pd.read_csv(S4 / "FigS4B_weighted_pairwise_tests.csv").set_index("comparison")
        check(f"{float(pw.loc['fac_w_vs_neither_w', 'p_t']):.3f}" == "0.283", "FigS4B FAC-vs-neither P differs")
        sc = pd.read_csv(S4 / "FigS4_Kscore_k1to10_islet_scores.csv")
        check(len(sc) == 220 and sorted(sc["k"].unique()) == list(range(1, 11)), "S4D: expected 220 islet-k rows")
    if "S5" in sets:
        per = pd.read_csv(S5 / "FigS5_weighted_per_islet_all40.csv")
        check(len(per) == 40 and int(per["n_waves"].sum()) == 1572, "FigS5: expected 40 islets / 1572 waves")
        summ = pd.read_csv(S5 / "FigS5_weighted_boxplot_summary_all40.csv").set_index("metric")
        check(np.allclose(summ.loc[["delta_only", "fac_only", "both", "neither"], "median"],
                          [46.07213438735178, 0.0, 23.61751152073732, 18.82352941176471]), "FigS5 medians differ")
        add = pd.read_csv(S5 / "FigS5_weighted_additivity_check.csv")
        check(bool(add["pass"].all()), "FigS5 additivity check failed")
    print(f"[values] key published values verified for set={todo}")


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--set", choices=["all", "main", "S3B", "S4", "S5"], default="all")
    args = parser.parse_args(argv)
    check_files(args.set)
    if args.set in ("all", "main"):
        check_inputs()
    check_workbooks()
    check_annotations()
    check_key_values(args.set)
    if errors:
        print(f"\nFAIL: {len(errors)} problem(s)")
        for e in errors:
            print(" -", e)
        return 1
    print("\nPASS: all Figure 2 checks passed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
