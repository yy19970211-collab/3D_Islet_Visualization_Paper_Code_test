#!/usr/bin/env python3
"""Holm family checks for the only three panels with a multiplicity family.

Policy (final, 2026-12-31):
  * Fig2C  all 40 islets, 3 pairwise comparisons among delta / FAC / neither: m = 3
  * Fig2D  k = 5, islet level, 3 pairwise comparisons among delta / FAC / alpha: m = 3
  * FigS5  all 40 islets, 6 pairwise comparisons among the four categories: m = 6

No other panel is family-adjusted.  Raw P values remain in the source tables.
Only Holm is reported (no Bonferroni).
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

FIG2 = Path(__file__).resolve().parents[1]
STATS = FIG2 / "results" / "tables"
S5_STATS = FIG2 / "Sfigure_5" / "results" / "tables"


def holm(pvals: list[float]) -> list[float]:
    p = np.asarray(pvals, dtype=float)
    m = len(p)
    order = np.argsort(p, kind="stable")
    out = np.empty(m, dtype=float)
    prev = 0.0
    for rank, idx in enumerate(order):
        val = min(1.0, (m - rank) * p[idx])
        prev = max(prev, val)
        out[idx] = prev
    return out.tolist()


def fig2c() -> pd.DataFrame:
    d = pd.read_csv(STATS / "Fig2C_weighted_pairwise_tests.csv")
    d = d[d["set"] == "all40"].copy()
    if len(d) != 3:
        raise ValueError(f"expected 3 Fig2C all40 comparisons, found {len(d)}")
    keep = ["comparison", "n", "mean_a", "mean_b", "median_a", "median_b",
            "mean_diff", "median_diff", "t", "p_t", "p_wilcoxon", "pos", "neg", "ties"]
    out = d[keep].rename(columns={"p_t": "p_raw"})
    out.insert(out.columns.get_loc("p_raw") + 1, "family_m", 3)
    out["p_holm"] = holm(out["p_raw"].tolist())
    return out


def fig2d() -> pd.DataFrame:
    d = pd.read_csv(STATS / "Fig2D_Kscore_k5_statistics.csv")
    d = d[(d["level"] == "islet") & (d["k"] == 5)].copy()
    if len(d) != 3:
        raise ValueError(f"expected 3 Fig2D islet k=5 comparisons, found {len(d)}")
    keep = ["level", "k", "comparison", "n", "mean_A", "median_A", "mean_B", "median_B",
            "mean_difference", "median_difference", "paired_t", "paired_p", "wilcoxon_p",
            "A_gt_B", "A_lt_B", "ties"]
    out = d[keep].rename(columns={"paired_p": "p_raw", "wilcoxon_p": "p_wilcoxon"})
    out.insert(out.columns.get_loc("p_raw") + 1, "family_m", 3)
    out["p_holm"] = holm(out["p_raw"].tolist())
    return out


def figs5() -> pd.DataFrame:
    d = pd.read_csv(S5_STATS / "FigS5_weighted_pairwise_tests.csv")
    if len(d) != 6:
        raise ValueError(f"expected 6 FigS5 pairwise comparisons, found {len(d)}")
    keep = ["comparison", "n", "median_a", "median_b", "mean_a", "mean_b",
            "mean_diff", "p_t", "p_wilcoxon", "a_gt_b", "a_lt_b", "ties"]
    out = d[keep].rename(columns={"p_t": "p_raw"})
    out.insert(out.columns.get_loc("p_raw") + 1, "family_m", 6)
    out["p_holm"] = holm(out["p_raw"].tolist())
    return out


def main() -> None:
    c = fig2c()
    d = fig2d()
    s = figs5()
    c.to_csv(STATS / "Fig2C_family_check.csv", index=False, lineterminator="\n")
    d.to_csv(STATS / "Fig2D_family_check.csv", index=False, lineterminator="\n")
    s.to_csv(S5_STATS / "FigS5_family_check.csv", index=False, lineterminator="\n")
    print("Fig2C family check (m=3):")
    print(c[["comparison", "p_raw", "p_holm"]].to_string(index=False))
    print("\nFig2D family check (m=3, islet k=5):")
    print(d[["comparison", "p_raw", "p_holm"]].to_string(index=False))
    print("\nFigS5 family check (m=6):")
    print(s[["comparison", "p_raw", "p_holm"]].to_string(index=False))


if __name__ == "__main__":
    main()
