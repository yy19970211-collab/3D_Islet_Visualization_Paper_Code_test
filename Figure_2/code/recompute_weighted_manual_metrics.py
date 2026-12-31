#!/usr/bin/env python3
"""Recompute weighted 1/n origin-weight occupancy for Figure 2C, S4B and S5.

Author decision: all manual group-level metrics use the weighted 1/n origin-weight
occupancy (same convention as Figure 3C/D and Figure 4E/F). Each baseline wave
distributes 1/n to each of its n origin sites; delta-associated, FAC-associated and
neither weights can therefore overlap.

Inputs (read-only)
------------------
Simplified_Code_SI/manual_labels/derived/wave_events.csv
Simplified_Code_SI/manual_labels/derived/site_identity.csv
Figure_2/data/2C/if22_islet_mapping.csv

Outputs
-------
Figure_2/results/tables/              Fig2C weighted per-islet / boxplot / stats tables
Figure_2/Sfigure_4/results/tables/    S4B weighted 22-IF tables
Figure_2/Sfigure_5/results/tables/    S5 weighted four-category tables

Usage
-----
    python Figure_2/code/recompute_weighted_manual_metrics.py

Environment: Python 3.12, numpy, pandas, scipy. No matplotlib required.
"""

from __future__ import annotations

import csv
import math
import statistics
from collections import Counter, defaultdict
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd
from scipy.stats import ttest_rel, wilcoxon

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
HERE = Path(__file__).resolve()
FIG2 = HERE.parents[1]                       # .../Figure_2
PKG = FIG2.parent                            # .../Simplified_Code_SI
MANUAL = PKG / "manual_labels" / "derived"
DATA_2C = FIG2 / "data" / "2C"
RESULT_TABLES = FIG2 / "results" / "tables"
S4_TABLES = FIG2 / "Sfigure_4" / "results" / "tables"
S5_TABLES = FIG2 / "Sfigure_5" / "results" / "tables"
# Single flat table directory per figure/Sfigure; keep the original variable
# names so the statistical code below is unchanged.
PLOT_TABLES = STATS_TABLES = ALL_TABLES = RESULT_TABLES
S4_PLOT = S4_STATS = S4_TABLES
S5_PLOT = S5_STATS = S5_TABLES

for _d in (RESULT_TABLES, S4_TABLES, S5_TABLES):
    _d.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------------------
# Definitions
# ---------------------------------------------------------------------------
DELTA = {"δ", "δFRCs"}
FAC = {"δFRCs", "nδFRCs"}
NEITHER = {"nδnF", "nδ"}
S5_MAP = {
    "δ": "delta_only",
    "δFRCs": "both",
    "nδFRCs": "fac_only",
    "nδnF": "neither",
    "nδ": "neither",
}

TOL_FULL = 1e-9

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def load_csv(path: Path) -> list[dict[str, str]]:
    with open(path, encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def split_sites(value: object) -> list[int]:
    raw = str(value).strip()
    if not raw:
        return []
    parts = [p.strip() for p in raw.replace(";", ",").split(",") if p.strip()]
    return [int(p) for p in parts]


def write_csv(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=False, encoding="utf-8-sig", lineterminator="\n")


def q1_q3(values: Iterable[float]) -> tuple[float, float]:
    arr = np.asarray(list(values), dtype=float)
    return float(np.percentile(arr, 25)), float(np.percentile(arr, 75))


def boxplot_summary(rows: list[dict], metrics: list[tuple[str, str]]) -> pd.DataFrame:
    """Long boxplot summary: median, quartiles, full range and mean (full-range whiskers)."""
    out = []
    for col, label in metrics:
        vals = [float(r[col]) for r in rows]
        q1, q3 = q1_q3(vals)
        out.append(
            {
                "metric": label,
                "n": len(vals),
                "median": statistics.median(vals),
                "q1": q1,
                "q3": q3,
                "min": min(vals),
                "max": max(vals),
                "mean": statistics.mean(vals),
            }
        )
    return pd.DataFrame(out)


def paired_tests(
    rows: list[dict],
    pairs: list[tuple[str, str, str]],
    set_label: str | None = None,
) -> pd.DataFrame:
    """Paired t-test, Wilcoxon and direction counts for metric pairs.

    pairs = [(column_a, column_b, comparison_name), ...]
    """
    out = []
    for a, b, name in pairs:
        x = [float(r[a]) for r in rows]
        y = [float(r[b]) for r in rows]
        d = [i - j for i, j in zip(x, y)]
        tt = ttest_rel(x, y)
        wx = wilcoxon(x, y)
        rec = {
            "comparison": name,
            "n": len(x),
            "mean_a": statistics.mean(x),
            "mean_b": statistics.mean(y),
            "median_a": statistics.median(x),
            "median_b": statistics.median(y),
            "mean_diff": statistics.mean(d),
            "median_diff": statistics.median(d),
            "t": float(tt.statistic),
            "p_t": float(tt.pvalue),
            "p_wilcoxon": float(wx.pvalue),
            "pos": int(sum(v > 0 for v in d)),
            "neg": int(sum(v < 0 for v in d)),
            "ties": int(sum(v == 0 for v in d)),
        }
        if set_label is not None:
            rec = {"set": set_label, **rec}
        out.append(rec)
    return pd.DataFrame(out)


def mouse_level(
    rows: list[dict],
    set_label: str,
    pairs: list[tuple[str, str, str]],
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Average per-islet values within each mouse, then run paired tests across mice."""
    by_mouse: dict[tuple[str, int], list[dict]] = defaultdict(list)
    for r in rows:
        by_mouse[(str(r["drug"]), int(r["mouse"]))].append(r)

    values = []
    for (drug, mouse), sub in sorted(by_mouse.items(), key=lambda kv: (kv[0][0], kv[0][1])):
        rec = {
            "set": set_label,
            "drug": drug,
            "mouse": mouse,
            "n_islets": len(sub),
        }
        for col in ("delta_w", "fac_w", "neither_w"):
            rec[col] = statistics.mean(float(r[col]) for r in sub)
        values.append(rec)
    values_df = pd.DataFrame(values)

    tests = []
    for a, b, name in pairs:
        x = [float(r[a]) for r in values]
        y = [float(r[b]) for r in values]
        d = [i - j for i, j in zip(x, y)]
        tt = ttest_rel(x, y)
        wx = wilcoxon(x, y)
        tests.append(
            {
                "set": set_label,
                "comparison": name,
                "n": len(x),
                "mean_a": statistics.mean(x),
                "mean_b": statistics.mean(y),
                "median_a": statistics.median(x),
                "median_b": statistics.median(y),
                "mean_diff": statistics.mean(d),
                "median_diff": statistics.median(d),
                "p_t": float(tt.pvalue),
                "p_wilcoxon": float(wx.pvalue),
                "pos": int(sum(v > 0 for v in d)),
                "neg": int(sum(v < 0 for v in d)),
                "ties": int(sum(v == 0 for v in d)),
            }
        )
    return pd.DataFrame(tests), values_df


# ---------------------------------------------------------------------------
# Load data and build per-wave / per-islet tables
# ---------------------------------------------------------------------------
def load_inputs() -> tuple[list[dict], dict[tuple[str, str, int], str], dict[tuple[str, str], str]]:
    events = load_csv(MANUAL / "wave_events.csv")
    site_rows = load_csv(MANUAL / "site_identity.csv")
    cat = {(r["drug"], r["islet"], int(r["site"])): r["category"] for r in site_rows}
    mapping_rows = load_csv(DATA_2C / "if22_islet_mapping.csv")
    if22_map = {(r["drug"], r["wave_events_islet"]): r["figure2d_islet"] for r in mapping_rows}
    return events, cat, if22_map


def build_tables(events: list[dict], cat: dict, if22_map: dict) -> tuple[pd.DataFrame, list[dict], dict]:
    baseline = [r for r in events if r["condition"] == "10G"]
    order = sorted(
        {(r["drug"], r["islet"]) for r in baseline},
        key=lambda k: (k[0], k[1]),
    )
    mouse_of = {}
    for r in baseline:
        mouse_of.setdefault((r["drug"], r["islet"]), int(r["mouse"]))

    acc = {
        k: {
            "n": 0,
            "dw": 0.0,
            "fw": 0.0,
            "ne": 0.0,
            "bd": 0,
            "bf": 0,
            "bn": 0,
            "multi": 0,
            "both": 0,
            "s5_do": 0.0,
            "s5_fo": 0.0,
            "s5_bo": 0.0,
            "s5_ne": 0.0,
            "s5_bdo": 0,
            "s5_bfo": 0,
            "s5_bbo": 0,
            "s5_bne": 0,
        }
        for k in order
    }

    wave_records: list[dict] = []
    for r in baseline:
        sites = split_sites(r["origins"])
        if not sites:
            continue
        if int(r.get("round_r", 0)) != 0:
            continue
        drug, islet = r["drug"], r["islet"]
        cats = []
        for s in sites:
            key = (drug, islet, s)
            if key not in cat:
                raise KeyError(f"Missing site identity for {key}")
            cats.append(cat[key])
        n = len(cats)
        n_delta = sum(1 for c in cats if c in DELTA)
        n_fac = sum(1 for c in cats if c in FAC)
        n_neither = sum(1 for c in cats if c in NEITHER)
        if n_delta + n_fac - sum(1 for c in cats if c == "δFRCs") + n_neither != n:
            raise AssertionError(f"Category accounting failed for {drug} {islet} event {r['event_index']}")

        dw = n_delta / n
        fw = n_fac / n
        nw = n_neither / n
        has_d = n_delta > 0
        has_f = n_fac > 0
        has_both = has_d and has_f
        has_neither = (not has_d) and (not has_f)

        a = acc[(drug, islet)]
        a["n"] += 1
        a["dw"] += dw
        a["fw"] += fw
        a["ne"] += nw
        a["bd"] += int(has_d)
        a["bf"] += int(has_f)
        a["bn"] += int(has_neither)
        a["multi"] += int(n > 1)
        a["both"] += int(has_both)
        for c in cats:
            w = 1.0 / n
            if c == "δ":
                a["s5_do"] += w
            elif c == "δFRCs":
                a["s5_bo"] += w
            elif c == "nδFRCs":
                a["s5_fo"] += w
            else:
                a["s5_ne"] += w
        a["s5_bdo"] += int(has_d and not has_f)
        a["s5_bfo"] += int(has_f and not has_d)
        a["s5_bbo"] += int(has_both)
        a["s5_bne"] += int(has_neither)

        wave_records.append(
            {
                "drug": drug,
                "islet": islet,
                "event_index": int(r["event_index"]),
                "n_origins": n,
                "n_delta": n_delta,
                "n_fac": n_fac,
                "n_neither": n_neither,
                "delta_weight": dw,
                "fac_weight": fw,
                "neither_weight": nw,
                "delta_assoc": has_d,
                "fac_assoc": has_f,
            }
        )

    per_rows = []
    for drug, islet in order:
        a = acc[(drug, islet)]
        n = a["n"]
        if n == 0:
            raise AssertionError(f"No classifiable baseline waves for {drug} {islet}")
        per_rows.append(
            {
                "drug": drug,
                "mouse": mouse_of[(drug, islet)],
                "islet": islet,
                "figure2d_islet": if22_map.get((drug, islet), ""),
                "in_if22": (drug, islet) in if22_map,
                "n_waves": n,
                # weighted 1/n metrics (percent of classifiable waves)
                "delta_w": 100.0 * a["dw"] / n,
                "fac_w": 100.0 * a["fw"] / n,
                "neither_w": 100.0 * a["ne"] / n,
                # S5 weighted origin-weight decomposition
                "delta_only_w": 100.0 * a["s5_do"] / n,
                "fac_only_w": 100.0 * a["s5_fo"] / n,
                "both_w": 100.0 * a["s5_bo"] / n,
                # binary any-origin reference any-origin metrics (reference only)
                "delta_bin": 100.0 * a["bd"] / n,
                "fac_bin": 100.0 * a["bf"] / n,
                "neither_bin": 100.0 * a["bn"] / n,
                "delta_only_bin": 100.0 * a["s5_bdo"] / n,
                "fac_only_bin": 100.0 * a["s5_bfo"] / n,
                "both_bin": 100.0 * a["s5_bbo"] / n,
                # descriptive wave-level fractions
                "multi_frac": 100.0 * a["multi"] / n,
                "both_wave_frac": 100.0 * a["both"] / n,
            }
        )
    per = pd.DataFrame(per_rows)

    # Sanity checks on the weighted decomposition.
    s5_sum = per["delta_only_w"] + per["fac_only_w"] + per["both_w"] + per["neither_w"]
    if float((s5_sum - 100.0).abs().max()) > 1e-9:
        raise AssertionError("S5 weighted categories do not sum to 100 per islet")
    if float((per["delta_w"] - (per["delta_only_w"] + per["both_w"])).abs().max()) > 1e-9:
        raise AssertionError("delta_w != delta_only_w + both_w")
    if float((per["fac_w"] - (per["fac_only_w"] + per["both_w"])).abs().max()) > 1e-9:
        raise AssertionError("fac_w != fac_only_w + both_w")
    # Wave-weight diagnostic explaining why weighted FAC is lower than binary FAC.
    def group_stats(name: str, subset: list[dict], weight_key: str) -> dict:
        n = len(subset)
        origin_counts = Counter(r["n_origins"] for r in subset)
        weights = [r[weight_key] for r in subset]
        n_lt1 = sum(1 for w in weights if w < 1.0 - 1e-12)
        n_multi = sum(1 for r in subset if r["n_origins"] > 1)
        return {
            "group": name,
            "weight_type": weight_key,
            "n_waves": n,
            "n_single_origin": origin_counts.get(1, 0),
            "n_double_origin": origin_counts.get(2, 0),
            "n_triple_origin": origin_counts.get(3, 0),
            "n_multi_origin": n_multi,
            "pct_multi_origin": 100.0 * n_multi / n,
            "n_weight_lt_1": n_lt1,
            "pct_weight_lt_1": 100.0 * n_lt1 / n,
            "mean_origin_weight": statistics.mean(weights),
        }

    diagnostic = pd.DataFrame(
        [
            group_stats("all_baseline_waves", wave_records, "delta_weight"),
            group_stats(
                "delta_associated_waves",
                [r for r in wave_records if r["delta_assoc"]],
                "delta_weight",
            ),
            group_stats(
                "fac_associated_waves",
                [r for r in wave_records if r["fac_assoc"]],
                "fac_weight",
            ),
        ]
    )
    meta = {
        "n_islets": len(per),
        "n_if22": int(per["in_if22"].sum()),
        "n_baseline_rows": len(baseline),
        "n_classifiable": len(wave_records),
        "n_empty_excluded": len(baseline) - len(wave_records),
        "n_gcg": int((per["drug"] == "GCG").sum()),
        "n_cyn": int((per["drug"] == "CYN").sum()),
    }
    return per, wave_records, {"meta": meta, "diagnostic": diagnostic}


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main() -> None:
    events, cat, if22_map = load_inputs()
    per, wave_records, extra = build_tables(events, cat, if22_map)
    meta = extra["meta"]
    diagnostic = extra["diagnostic"]

    if meta["n_islets"] != 40 or meta["n_if22"] != 22:
        raise AssertionError(f"Unexpected islet counts: {meta}")

    per_records = per.to_dict("records")
    per_lookup = {(r["drug"], r["islet"]): r for r in per_records}

    # ---- subsets ----
    sets = [
        ("all40", per_records),
        ("if22", [r for r in per_records if r["in_if22"]]),
        ("GCG", [r for r in per_records if r["drug"] == "GCG"]),
        ("CYN", [r for r in per_records if r["drug"] == "CYN"]),
        (
            "GCG_if22",
            [r for r in per_records if r["drug"] == "GCG" and r["in_if22"]],
        ),
        (
            "CYN_if22",
            [r for r in per_records if r["drug"] == "CYN" and r["in_if22"]],
        ),
    ]

    # ---- plot tables: Fig2C (40) ----
    fig2c_plot = pd.DataFrame(
        [
            {
                "drug": r["drug"],
                "mouse": r["mouse"],
                "islet": r["islet"],
                "n_waves": r["n_waves"],
                "delta_pct": r["delta_w"],
                "fac_pct": r["fac_w"],
                "neither_pct": r["neither_w"],
            }
            for r in per_records
        ]
    )
    write_csv(fig2c_plot, PLOT_TABLES / "Fig2C_weighted_per_islet_all40.csv")
    write_csv(
        boxplot_summary(
            per_records,
            [
                ("delta_w", "delta"),
                ("fac_w", "fac"),
                ("neither_w", "neither"),
            ],
        ),
        PLOT_TABLES / "Fig2C_weighted_boxplot_summary_all40.csv",
    )

    # ---- plot tables: S4B (22) ----
    if22_records = [r for r in per_records if r["in_if22"]]
    s4b_plot = pd.DataFrame(
        [
            {
                "drug": r["drug"],
                "mouse": r["mouse"],
                "islet": r["islet"],
                "figure2d_islet": r["figure2d_islet"],
                "n_waves": r["n_waves"],
                "delta_pct": r["delta_w"],
                "fac_pct": r["fac_w"],
                "neither_pct": r["neither_w"],
            }
            for r in if22_records
        ]
    )
    write_csv(s4b_plot, S4_PLOT / "FigS4B_weighted_per_islet_if22.csv")
    write_csv(
        boxplot_summary(
            if22_records,
            [
                ("delta_w", "delta"),
                ("fac_w", "fac"),
                ("neither_w", "neither"),
            ],
        ),
        S4_PLOT / "FigS4B_weighted_boxplot_summary_if22.csv",
    )

    # ---- plot tables: S5 (40) ----
    s5_plot = pd.DataFrame(
        [
            {
                "drug": r["drug"],
                "mouse": r["mouse"],
                "islet": r["islet"],
                "n_waves": r["n_waves"],
                "delta_only_pct": r["delta_only_w"],
                "fac_only_pct": r["fac_only_w"],
                "both_pct": r["both_w"],
                "neither_pct": r["neither_w"],
            }
            for r in per_records
        ]
    )
    write_csv(s5_plot, S5_PLOT / "FigS5_weighted_per_islet_all40.csv")
    write_csv(
        boxplot_summary(
            per_records,
            [
                ("delta_only_w", "delta_only"),
                ("fac_only_w", "fac_only"),
                ("both_w", "both"),
                ("neither_w", "neither"),
            ],
        ),
        S5_PLOT / "FigS5_weighted_boxplot_summary_all40.csv",
    )

    # ---- Fig2C group summary (wide internal + long output) ----
    metric_cols = [
        ("delta_w", "delta_pct"),
        ("fac_w", "fac_pct"),
        ("neither_w", "neither_pct"),
    ]
    summary_wide = []
    summary_long = []
    summary_audit = []
    for label, rows in sets:
        wide = {"set": label, "n": len(rows)}
        audit_wide = {"set": label, "n": len(rows)}
        for col, metric in metric_cols:
            vals = [float(r[col]) for r in rows]
            med = statistics.median(vals)
            mean = statistics.mean(vals)
            q1, q3 = q1_q3(vals)
            wide[f"{metric}_median"] = med
            wide[f"{metric}_mean"] = mean
            base = metric.replace("_pct", "")
            bin_vals = [float(r[col.replace("_w", "_bin")]) for r in rows]
            audit_wide[f"{base}_bin_median"] = statistics.median(bin_vals)
            audit_wide[f"{base}_bin_mean"] = statistics.mean(bin_vals)
            audit_wide[f"{base}_w_median"] = med
            audit_wide[f"{base}_w_mean"] = mean
            summary_long.append(
                {
                    "set": label,
                    "metric": metric,
                    "n": len(rows),
                    "median": med,
                    "mean": mean,
                    "q1": q1,
                    "q3": q3,
                    "min": min(vals),
                    "max": max(vals),
                }
            )
        summary_wide.append(wide)
        summary_audit.append(audit_wide)
    write_csv(
        pd.DataFrame(summary_long),
        STATS_TABLES / "Fig2C_weighted_group_summary.csv",
    )

    # ---- Fig2C pairwise tests (weighted) ----
    pairs_2c = [
        ("delta_w", "fac_w", "delta_w_vs_fac_w"),
        ("delta_w", "neither_w", "delta_w_vs_neither_w"),
        ("fac_w", "neither_w", "fac_w_vs_neither_w"),
    ]
    pair_frames = []
    for label, rows in sets:
        pair_frames.append(paired_tests(rows, pairs_2c, set_label=label))
    pair_df = pd.concat(pair_frames, ignore_index=True)
    pair_df = pair_df[
        [
            "set",
            "comparison",
            "n",
            "mean_a",
            "mean_b",
            "median_a",
            "median_b",
            "mean_diff",
            "median_diff",
            "t",
            "p_t",
            "p_wilcoxon",
            "pos",
            "neg",
            "ties",
        ]
    ]
    write_csv(pair_df, STATS_TABLES / "Fig2C_weighted_pairwise_tests.csv")

    # ---- Fig2C mouse-level values and tests ----
    mouse_pairs = [
        ("delta_w", "fac_w", "delta_w_vs_fac_w"),
        ("delta_w", "neither_w", "delta_w_vs_neither_w"),
        ("fac_w", "neither_w", "fac_w_vs_neither_w"),
    ]
    mouse_test_frames = []
    mouse_value_frames = []
    for label in ("all40", "if22"):
        rows = per_records if label == "all40" else if22_records
        mt, mv = mouse_level(rows, label, mouse_pairs)
        mouse_test_frames.append(mt)
        mouse_value_frames.append(mv)
    mouse_tests = pd.concat(mouse_test_frames, ignore_index=True)
    mouse_tests = mouse_tests[
        [
            "set",
            "comparison",
            "n",
            "mean_a",
            "mean_b",
            "median_a",
            "median_b",
            "mean_diff",
            "median_diff",
            "p_t",
            "p_wilcoxon",
            "pos",
            "neg",
            "ties",
        ]
    ]
    write_csv(mouse_tests, STATS_TABLES / "Fig2C_weighted_mouse_level_tests.csv")
    mouse_values = pd.concat(mouse_value_frames, ignore_index=True)
    mouse_values = mouse_values[
        [
            "set",
            "drug",
            "mouse",
            "n_islets",
            "delta_w",
            "fac_w",
            "neither_w",
        ]
    ]
    write_csv(mouse_values, STATS_TABLES / "Fig2C_weighted_mouse_level_values.csv")

    write_csv(diagnostic, STATS_TABLES / "Fig2C_wave_weight_diagnostic.csv")

    # ---- S4B summary, pairwise and mouse-level (weighted 22) ----
    s4b_summary = []
    for col, metric in metric_cols:
        vals = [float(r[col]) for r in if22_records]
        q1, q3 = q1_q3(vals)
        s4b_summary.append(
            {
                "metric": metric,
                "n": len(vals),
                "median": statistics.median(vals),
                "mean": statistics.mean(vals),
                "q1": q1,
                "q3": q3,
                "min": min(vals),
                "max": max(vals),
            }
        )
    write_csv(
        pd.DataFrame(s4b_summary),
        S4_STATS / "FigS4B_weighted_group_summary.csv",
    )
    s4b_pairs = paired_tests(if22_records, pairs_2c)
    s4b_pairs = s4b_pairs[
        [
            "comparison",
            "n",
            "mean_a",
            "mean_b",
            "median_a",
            "median_b",
            "mean_diff",
            "median_diff",
            "t",
            "p_t",
            "p_wilcoxon",
            "pos",
            "neg",
            "ties",
        ]
    ]
    write_csv(s4b_pairs, S4_STATS / "FigS4B_weighted_pairwise_tests.csv")

    s4b_mouse_tests, s4b_mouse_values = mouse_level(if22_records, "if22", mouse_pairs)
    s4b_mouse_tests = s4b_mouse_tests[
        [
            "set",
            "comparison",
            "n",
            "mean_a",
            "mean_b",
            "median_a",
            "median_b",
            "mean_diff",
            "median_diff",
            "p_t",
            "p_wilcoxon",
            "pos",
            "neg",
            "ties",
        ]
    ]
    write_csv(
        s4b_mouse_tests,
        S4_STATS / "FigS4B_weighted_mouse_level_tests.csv",
    )
    write_csv(
        s4b_mouse_values[
            ["set", "drug", "mouse", "n_islets", "delta_w", "fac_w", "neither_w"]
        ],
        S4_STATS / "FigS4B_weighted_mouse_level_values.csv",
    )

    # ---- S5 weighted summary, pairwise tests and additivity ----
    s5_metrics = [
        ("delta_only_w", "delta_only"),
        ("fac_only_w", "fac_only"),
        ("both_w", "both"),
        ("neither_w", "neither"),
    ]
    s5_summary = []
    for col, metric in s5_metrics:
        vals = [float(r[col]) for r in per_records]
        q1, q3 = q1_q3(vals)
        s5_summary.append(
            {
                "metric": metric,
                "n": len(vals),
                "median": statistics.median(vals),
                "mean": statistics.mean(vals),
                "q1": q1,
                "q3": q3,
                "min": min(vals),
                "max": max(vals),
            }
        )
    s5_summary_df = pd.DataFrame(s5_summary)
    write_csv(s5_summary_df, S5_STATS / "FigS5_weighted_group_summary.csv")

    s5_pairs = [
        ("delta_only_w", "fac_only_w", "delta_only_vs_fac_only"),
        ("delta_only_w", "both_w", "delta_only_vs_both"),
        ("delta_only_w", "neither_w", "delta_only_vs_neither"),
        ("fac_only_w", "both_w", "fac_only_vs_both"),
        ("fac_only_w", "neither_w", "fac_only_vs_neither"),
        ("both_w", "neither_w", "both_vs_neither"),
    ]
    s5_tests = paired_tests(per_records, s5_pairs)
    s5_tests = s5_tests.rename(
        columns={
            "pos": "a_gt_b",
            "neg": "a_lt_b",
        }
    )
    s5_tests = s5_tests[
        [
            "comparison",
            "n",
            "median_a",
            "median_b",
            "mean_a",
            "mean_b",
            "mean_diff",
            "p_t",
            "p_wilcoxon",
            "a_gt_b",
            "a_lt_b",
            "ties",
        ]
    ]
    write_csv(s5_tests, S5_STATS / "FigS5_weighted_pairwise_tests.csv")

    s5_sum_values = {
        r["metric"]: (r["median"], r["mean"]) for r in s5_summary
    }
    per_s5_sum = (
        per["delta_only_w"] + per["fac_only_w"] + per["both_w"] + per["neither_w"]
    )
    delta_med = float(np.median([r["delta_w"] for r in per_records]))
    fac_med = float(np.median([r["fac_w"] for r in per_records]))
    sum_medians = float(sum(v[0] for v in s5_sum_values.values()))
    sum_means = float(sum(v[1] for v in s5_sum_values.values()))
    additivity = pd.DataFrame(
        [
            {
                "check": "max_abs_per_islet_sum_minus_100",
                "value": float((per_s5_sum - 100.0).abs().max()),
                "expected": 0.0,
                "tolerance": 1e-9,
                "pass": bool(float((per_s5_sum - 100.0).abs().max()) <= 1e-9),
                "note": "Each islet's four weighted categories sum to 100%.",
            },
            {
                "check": "sum_of_medians",
                "value": sum_medians,
                "expected": "not constrained",
                "tolerance": "",
                "pass": True,
                "note": f"Medians are independent and need not sum to 100; report as {sum_medians:.2f}.",
            },
            {
                "check": "sum_of_means",
                "value": sum_means,
                "expected": 100.0,
                "tolerance": 1e-9,
                "pass": bool(abs(sum_means - 100.0) <= 1e-9),
                "note": "Means sum to 100% because each islet sums to 100%.",
            },
            {
                "check": "median_delta_only_plus_both",
                "value": float(
                    np.median([r["delta_only_w"] + r["both_w"] for r in per_records])
                ),
                "expected": delta_med,
                "tolerance": 1e-9,
                "pass": bool(
                    abs(
                        float(
                            np.median(
                                [r["delta_only_w"] + r["both_w"] for r in per_records]
                            )
                        )
                        - delta_med
                    )
                    <= 1e-9
                ),
                "note": f"Equals the weighted delta-associated median ({delta_med:.2f}).",
            },
            {
                "check": "median_fac_only_plus_both",
                "value": float(
                    np.median([r["fac_only_w"] + r["both_w"] for r in per_records])
                ),
                "expected": fac_med,
                "tolerance": 1e-9,
                "pass": bool(
                    abs(
                        float(
                            np.median(
                                [r["fac_only_w"] + r["both_w"] for r in per_records]
                            )
                        )
                        - fac_med
                    )
                    <= 1e-9
                ),
                "note": f"Equals the weighted FAC-associated median ({fac_med:.2f}).",
            },
            {
                "check": "max_abs_delta_assoc_minus_delta_only_plus_both",
                "value": float(
                    (
                        per["delta_w"] - (per["delta_only_w"] + per["both_w"])
                    ).abs().max()
                ),
                "expected": 0.0,
                "tolerance": 1e-9,
                "pass": True,
                "note": "delta-associated weight = delta-only + both.",
            },
            {
                "check": "max_abs_fac_assoc_minus_fac_only_plus_both",
                "value": float(
                    (per["fac_w"] - (per["fac_only_w"] + per["both_w"])).abs().max()
                ),
                "expected": 0.0,
                "tolerance": 1e-9,
                "pass": True,
                "note": "FAC-associated weight = FAC-only + both.",
            },
        ]
    )
    write_csv(additivity, S5_STATS / "FigS5_weighted_additivity_check.csv")

    # -----------------------------------------------------------------------
    # Human-readable report
    # -----------------------------------------------------------------------
    lines: list[str] = []
    lines.append("Figure 2 weighted 1/n origin-weight recomputation report")
    lines.append("=" * 72)
    lines.append("Inputs: manual_labels/derived/wave_events.csv")
    lines.append("        manual_labels/derived/site_identity.csv")
    lines.append("        Figure_2/data/2C/if22_islet_mapping.csv")
    lines.append("")
    lines.append(
        f"Cohort: 40 islets ({meta['n_gcg']} GCG + {meta['n_cyn']} CYN), "
        f"{meta['n_baseline_rows']} baseline 10G rows, {meta['n_empty_excluded']} empty-origin "
        f"excluded, {meta['n_classifiable']} classifiable waves; 22-IF subset = "
        f"{meta['n_if22']} islets."
    )
    lines.append("")
    lines.append("Definition: each baseline wave distributes 1/n to each of its n origin sites;")
    lines.append("delta-associated = weight on delta or deltaFRCs origins; FAC-associated = weight")
    lines.append("on deltaFRCs or ndeltaFRCs origins; neither = weight on ndelta nF or ndelta origins.")
    lines.append("The three groups can overlap on deltaFRCs origins.")
    lines.append("")

    def fmt_set(label: str) -> dict:
        return next(r for r in summary_wide if r["set"] == label)

    a40 = fmt_set("all40")
    a22 = fmt_set("if22")
    lines.append("1. Figure 2C (40 islets, weighted):")
    lines.append(
        f"   medians delta/FAC/neither = {a40['delta_pct_median']:.2f} / "
        f"{a40['fac_pct_median']:.2f} / {a40['neither_pct_median']:.2f}; "
        f"means = {a40['delta_pct_mean']:.2f} / {a40['fac_pct_mean']:.2f} / "
        f"{a40['neither_pct_mean']:.2f}"
    )
    for _, r in pair_df[pair_df["set"] == "all40"].iterrows():
        lines.append(
            f"   {r['comparison']}: p_t = {r['p_t']:.3g}, p_Wilcoxon = {r['p_wilcoxon']:.3g}, "
            f"direction = {int(r['pos'])}/{int(r['neg'])}/{int(r['ties'])}"
        )
    for _, r in mouse_tests[mouse_tests["set"] == "all40"].iterrows():
        lines.append(
            f"   mouse-level {r['comparison']}: p_t = {r['p_t']:.3g}, "
            f"p_Wilcoxon = {r['p_wilcoxon']:.3g}, direction = {int(r['pos'])}/{int(r['neg'])}"
        )
    lines.append("")
    lines.append("2. Figure S4B (22-IF islets, weighted):")
    lines.append(
        f"   medians delta/FAC/neither = {a22['delta_pct_median']:.2f} / "
        f"{a22['fac_pct_median']:.2f} / {a22['neither_pct_median']:.2f}; "
        f"means = {a22['delta_pct_mean']:.2f} / {a22['fac_pct_mean']:.2f} / "
        f"{a22['neither_pct_mean']:.2f}"
    )
    for _, r in pair_df[pair_df["set"] == "if22"].iterrows():
        lines.append(
            f"   {r['comparison']}: p_t = {r['p_t']:.3g}, p_Wilcoxon = {r['p_wilcoxon']:.3g}, "
            f"direction = {int(r['pos'])}/{int(r['neg'])}/{int(r['ties'])}"
        )
    lines.append("")
    lines.append("3. Figure S5 (40 islets, weighted four-category origin-weight decomposition):")
    lines.append(
        "   medians delta-only/FAC-only/Both/Neither = "
        + " / ".join(f"{r['median']:.2f}" for r in s5_summary)
    )
    lines.append(
        "   means   delta-only/FAC-only/Both/Neither = "
        + " / ".join(f"{r['mean']:.2f}" for r in s5_summary)
    )
    lines.append(
        f"   sum of medians = {sum(r['median'] for r in s5_summary):.2f} "
        "(medians are independent and need not sum to 100); "
        f"sum of means = {sum(r['mean'] for r in s5_summary):.2f}"
    )
    for _, r in s5_tests.iterrows():
        lines.append(
            f"   {r['comparison']}: p_t = {r['p_t']:.3g}, p_Wilcoxon = {r['p_wilcoxon']:.3g}, "
            f"direction = {int(r['a_gt_b'])}/{int(r['a_lt_b'])}/{int(r['ties'])}"
        )
    lines.append("")
    lines.append("All values above are final; no alternative definitions are reported.")
    lines.append("")
    # Console summary (short).
    print("Weighted recomputation complete.")
    print(
        "Fig2C (40): median delta/FAC/neither = "
        f"{a40['delta_pct_median']:.2f} / {a40['fac_pct_median']:.2f} / "
        f"{a40['neither_pct_median']:.2f}"
    )
    print(
        "S4B (22):  median delta/FAC/neither = "
        f"{a22['delta_pct_median']:.2f} / {a22['fac_pct_median']:.2f} / "
        f"{a22['neither_pct_median']:.2f}"
    )
    print(
        "S5 (40):   median delta-only/FAC-only/Both/Neither = "
        + " / ".join(f"{r['median']:.2f}" for r in s5_summary)
    )
    print("Tables written to:", RESULT_TABLES)


if __name__ == "__main__":
    main()
