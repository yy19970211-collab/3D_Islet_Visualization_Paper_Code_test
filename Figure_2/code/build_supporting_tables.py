#!/usr/bin/env python3
"""Build the supporting Figure 2 / Sfigure_3 / Sfigure_4 result tables.

This script curates the tables derived from canonical intermediate results:

  * Figure 2D / S4D K-score tables (from the radial K-score outputs written by
    ``code/2D/fig2_radial_analysis.py`` into ``results/tables/``);
  * Figure S3B signal-correlation plotted values and brackets (from the raw-derived
    3 x 22 islet matrix produced by ``code/S3B/recompute_S3B_from_raw.py``;
    two-sided paired t-tests across the 22 islets);
The weighted Fig2C / S4B / S5 tables are produced by
``code/recompute_weighted_manual_metrics.py``.

Environment: Python 3.12, numpy, pandas, openpyxl, scipy (no matplotlib).
"""

from __future__ import annotations

import argparse
import warnings
from pathlib import Path

import pandas as pd

warnings.filterwarnings("ignore", message=".*Workbook contains no default style.*")

HERE = Path(__file__).resolve()
FIG2 = HERE.parents[1]

RESULT_TABLES = FIG2 / "results" / "tables"
S3_TABLES = FIG2 / "Sfigure_3" / "results" / "tables"
S4_TABLES = FIG2 / "Sfigure_4" / "results" / "tables"

for _d in (RESULT_TABLES, S3_TABLES, S4_TABLES):
    _d.mkdir(parents=True, exist_ok=True)


def write_csv(df: pd.DataFrame, path: Path, *, lineterminator: str = "\n") -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=False, encoding="utf-8-sig", lineterminator=lineterminator)


# ---------------------------------------------------------------------------
# 1. K-score tables (Figure 2D and S4D) — from the radial analysis outputs
# ---------------------------------------------------------------------------
def build_k_score_tables() -> None:
    allk = pd.read_csv(RESULT_TABLES / "fig2_radial_all_k_islet_scores.csv")
    stats = pd.read_csv(RESULT_TABLES / "fig2_radial_statistics.csv")
    manifest = pd.read_csv(RESULT_TABLES / "fig2_radial_sample_manifest.csv")
    selfstat = pd.read_csv(RESULT_TABLES / "fig2_radial_self_kept_k5_statistics.csv")

    score_cols = [
        "batch", "islet", "mouse", "k", "n_cells", "n_events", "n_delta",
        "n_alpha", "n_frc", "delta", "alpha", "frc",
    ]
    k5 = allk[allk["k"] == 5][score_cols].copy()
    k1to10 = allk[allk["k"].between(1, 10)][score_cols].copy()

    def differences(df: pd.DataFrame) -> pd.DataFrame:
        out = df[["batch", "islet", "mouse", "k"]].copy()
        out["delta_minus_alpha"] = df["delta"] - df["alpha"]
        out["delta_minus_frc"] = df["delta"] - df["frc"]
        out["frc_minus_alpha"] = df["frc"] - df["alpha"]
        return out

    # Figure 2D (k = 5)
    write_csv(k5, RESULT_TABLES / "Fig2D_Kscore_k5_islet_scores.csv")
    write_csv(differences(k5), RESULT_TABLES / "Fig2D_Kscore_k5_differences.csv")
    write_csv(manifest, RESULT_TABLES / "Fig2D_Kscore_sample_manifest.csv")
    write_csv(stats[stats["k"] == 5].copy(), RESULT_TABLES / "Fig2D_Kscore_k5_statistics.csv")
    write_csv(selfstat.copy(), RESULT_TABLES / "Fig2D_Kscore_self_kept_k5_statistics.csv")

    # Figure S4D (k = 1-10 robustness; k = 5 included)
    write_csv(k1to10, S4_TABLES / "FigS4_Kscore_k1to10_islet_scores.csv")
    write_csv(k5, S4_TABLES / "FigS4_Kscore_k5_islet_scores.csv")
    write_csv(differences(k1to10), S4_TABLES / "FigS4_Kscore_k1to10_differences.csv")
    write_csv(manifest, S4_TABLES / "FigS4_Kscore_sample_manifest.csv")
    write_csv(stats[stats["k"].between(1, 10)].copy(), S4_TABLES / "FigS4_Kscore_k1to10_statistics.csv")
    write_csv(stats[stats["k"] == 5].copy(), S4_TABLES / "FigS4_Kscore_k5_statistics.csv")
    write_csv(selfstat.copy(), S4_TABLES / "FigS4_Kscore_self_kept_k5_statistics.csv")


# ---------------------------------------------------------------------------
# 2. Figure S3B — signal-correlation values and brackets
# ---------------------------------------------------------------------------
def build_s3_tables() -> None:
    # S3B signal-correlation values and brackets, recomputed from the shipped
    # 3 x 22 islet-level matrix (one row per correlation pair, one column per
    # islet).  Values printed in the figure are across-islet medians; brackets
    # are two-sided paired t-tests across the 22 islets.
    import numpy as np
    from scipy import stats

    matrix_path = S3_TABLES / "overlap_correlation.xlsx"
    matrix_label = "Figure_2/Sfigure_3/results/tables/overlap_correlation.xlsx"
    corr_mat = pd.read_excel(matrix_path, header=None)
    groups = ["Tdt & IF-SST", "Tdt & IF-GCG", "IF-SST & IF-GCG"]
    assert corr_mat.shape == (3, 22), corr_mat.shape
    corr_rows = []
    for group, (_, row) in zip(groups, corr_mat.iterrows()):
        x = row.to_numpy(float)
        med = float(np.median(x))
        sd = float(np.std(x, ddof=1))
        corr_rows.append({
            "group": group,
            "plotted_value": round(med, 2),
            "annotation": "value printed above box",
            "source_note": (
                f"Median across 22 islets = {med:.6f} (printed {med:.2f}); "
                f"sample SD {sd:.2f}; recomputed from 3x22 overlap_correlation.xlsx."
            ),
            "source_file": matrix_label,
        })
    corr = pd.DataFrame(corr_rows)
    write_csv(corr, S3_TABLES / "S3B_signal_correlation_plotted_values.csv", lineterminator="\r\n")

    bracket_rows = []
    for ia, ib, label in [(0, 1, "p < 0.001"), (1, 2, "p < 0.001")]:
        test = stats.ttest_rel(corr_mat.iloc[ia], corr_mat.iloc[ib])
        p = float(test.pvalue)
        bracket_rows.append({
            "group_a": groups[ia],
            "group_b": groups[ib],
            "bracket_label": label,
            "test_note": (
                f"Two-sided paired t-test across 22 islets, P = {p:.5g}; "
                "3x22 matrix: overlap_correlation.xlsx."
            ),
            "source_file": matrix_label,
        })
    brackets = pd.DataFrame(bracket_rows)
    write_csv(brackets, S3_TABLES / "S3B_signal_correlation_brackets.csv", lineterminator="\r\n")


def main(argv=None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--only", nargs="+", choices=["k", "s3"], default=None,
                        help="Build only the selected section(s); default: all.")
    args = parser.parse_args(argv)
    todo = args.only or ["k", "s3"]
    if "k" in todo:
        build_k_score_tables()
    if "s3" in todo:
        build_s3_tables()
    print("Supporting tables written:", ", ".join(todo))
    print("K-score: Figure_2/results/tables/Fig2D_Kscore_*.csv; "
          "Figure_2/Sfigure_4/results/tables/FigS4_Kscore_*.csv")
    print("S3B: Figure_2/Sfigure_3/results/tables/S3B_signal_correlation_*.csv")


if __name__ == "__main__":
    main()
