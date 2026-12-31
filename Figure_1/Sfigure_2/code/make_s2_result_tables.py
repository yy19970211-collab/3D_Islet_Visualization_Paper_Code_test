#!/usr/bin/env python3
"""Build the statistics and plotting tables for Figure S2 (FigS2).

Run (Python with numpy and pandas):

    python Figure_1/Sfigure_2/code/make_s2_result_tables.py

The input is the shared top-level manual-label table
``manual_labels/derived/FigS1C_WIS_frequencies.csv``: one row per annotated
wave-initiation site per islet (185 rows, 40 islets), where firing_frequency is
the summed 1/k origin weight of that site divided by the number of classifiable
waves.  The CSV is copied verbatim to ``results/tables/S2_per_islet_WIS_bars.csv``;
all derived tables are cross-checked against the 40-islet baseline tables used
in Figure 1D/1E and against the baseline wave events.
"""
from __future__ import annotations

import shutil
from pathlib import Path

import numpy as np
import pandas as pd

CODE_DIR = Path(__file__).resolve().parent
SFIG_ROOT = CODE_DIR.parent
FIG_ROOT = SFIG_ROOT.parent
PKG_ROOT = FIG_ROOT.parent
MANUAL_DERIVED = PKG_ROOT / "manual_labels" / "derived"
TABLES_DIR = SFIG_ROOT / "results" / "tables"
MAIN_TABLES = FIG_ROOT / "results" / "tables"
TABLES_DIR.mkdir(parents=True, exist_ok=True)

FREQ_CSV = MANUAL_DERIVED / "FigS1C_WIS_frequencies.csv"
PREV_CSV = MAIN_TABLES / "Fig1E_equal_occupancy_null.csv"
EVENTS_XLSX = MANUAL_DERIVED / "fig1_baseline_wave_events.xlsx"


def write_csv(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=False, encoding="utf-8")
    print(f"wrote {path.relative_to(FIG_ROOT)} ({len(df)} rows)")


def parse_origins(value) -> list[int]:
    if pd.isna(value):
        return []
    text = str(value).strip()
    if text in {"", "nan", "None", "r"}:
        return []
    return [int(float(part)) for part in text.replace(";", ",").split(",") if part.strip()]


# ---------------------------------------------------------------------------
# 1. Load canonical inputs
# ---------------------------------------------------------------------------
s2_freq = pd.read_csv(FREQ_CSV)
prev = pd.read_csv(PREV_CSV)
events = pd.read_excel(EVENTS_XLSX)
events["origin_sites"] = events["origins"].apply(parse_origins)

checks: list[dict] = []


def add_check(name: str, passed: bool, detail: str) -> None:
    checks.append({"check": name, "passed": bool(passed), "detail": detail})


# ---------------------------------------------------------------------------
# 2. Per-panel order and per-islet summaries
# ---------------------------------------------------------------------------
groups = list(s2_freq.groupby(["batch", "mouse", "islet"], sort=False))
panel_rows = []
summary_rows = []
for panel_index, ((batch, mouse, islet), grp) in enumerate(groups, start=1):
    grp_sorted = grp.sort_values("site")
    freq = grp_sorted["firing_frequency"].to_numpy(float)
    sites = grp_sorted["site"].to_numpy(int)
    active_mask = freq > 0
    active_freq = freq[active_mask]
    dominant_idx = int(np.argmax(freq))
    entropy = float(-np.sum(active_freq * np.log(active_freq))) if active_freq.size else np.nan
    norm_entropy = (
        float(entropy / np.log(active_freq.size)) if active_freq.size > 1 else np.nan
    )
    n_waves = int(grp_sorted["n_classifiable_waves"].iloc[0])
    row = {
        "panel_index": panel_index,
        "batch": batch,
        "mouse": int(mouse),
        "islet": islet,
        "n_sites_shown": int(len(grp_sorted)),
        "n_active_sites": int(active_mask.sum()),
        "n_zero_sites": int((~active_mask).sum()),
        "n_classifiable_waves": n_waves,
        "sum_frequency": float(freq.sum()),
        "dominant_site": int(sites[dominant_idx]),
        "dominant_frequency": float(freq[dominant_idx]),
        "dominant_percent": float(freq[dominant_idx] * 100.0),
    }
    panel_rows.append(row)
    summary_rows.append(
        {
            **row,
            "min_nonzero_frequency": float(active_freq.min()) if active_freq.size else np.nan,
            "non_dominant_max_frequency": (
                float(np.sort(active_freq)[-2]) if active_freq.size > 1 else np.nan
            ),
            "entropy_nats": entropy,
            "entropy_normalized": norm_entropy,
        }
    )

panel_order = pd.DataFrame(panel_rows)
per_islet_summary = pd.DataFrame(summary_rows)
write_csv(panel_order, TABLES_DIR / "S2_panel_order.csv")
write_csv(per_islet_summary, TABLES_DIR / "S2_per_islet_summary_stats.csv")

# Canonical site-level plot input (verbatim copy)
shutil.copy2(FREQ_CSV, TABLES_DIR / "S2_per_islet_WIS_bars.csv")
print("wrote Sfigure_2/results/tables/S2_per_islet_WIS_bars.csv (canonical copy)")

# Zero-frequency sites (zero-height bars in the final 40-panel figure)
zero_sites = s2_freq.loc[s2_freq["firing_frequency"] == 0].copy()
zero_sites["note"] = (
    "Listed in the S2 site table with firing_frequency = 0; shown as a zero-height bar; "
    "not counted in Fig1D K_active_sites (active sites only)."
)
zero_sites = zero_sites[["batch", "mouse", "islet", "site", "firing_frequency", "n_classifiable_waves", "note"]]
write_csv(zero_sites, TABLES_DIR / "S2_zero_frequency_sites.csv")

# ---------------------------------------------------------------------------
# 3. Cross-check against Figure 1D/1E and against raw wave events
# ---------------------------------------------------------------------------
prev_keyed = prev.rename(columns={"instance": "islet"})
comparison = panel_order.merge(
    prev_keyed[
        [
            "batch",
            "mouse",
            "islet",
            "N_waves",
            "K_active_sites",
            "observed_pdom",
        ]
    ],
    on=["batch", "mouse", "islet"],
    how="left",
    validate="one_to_one",
)

# Recompute weighted firing frequencies from the raw wave events
recomputed: dict[tuple[str, str, str], dict[int, float]] = {}
for (batch, mouse, islet), grp in events[events["round_r"] == 0].groupby(
    ["batch", "mouse", "islet"], sort=False
):
    n_class = len(grp)
    counts: dict[int, float] = {}
    for origin_list in grp["origin_sites"]:
        if not origin_list:
            continue
        weight = 1.0 / len(origin_list)
        for site in origin_list:
            counts[site] = counts.get(site, 0.0) + weight
    recomputed[(batch, mouse, islet)] = {
        site: value / n_class for site, value in counts.items() if value > 0
    }

recompute_match = []
for row in panel_order.itertuples(index=False):
    key = (row.batch, row.mouse, row.islet)
    s2_nonzero = {
        int(r.site): float(r.firing_frequency)
        for r in s2_freq.loc[
            (s2_freq["batch"] == row.batch)
            & (s2_freq["mouse"] == row.mouse)
            & (s2_freq["islet"] == row.islet)
        ].itertuples(index=False)
        if float(r.firing_frequency) > 0
    }
    rec = recomputed.get(key, {})
    recompute_match.append(
        set(s2_nonzero) == set(rec)
        and all(abs(s2_nonzero[s] - rec[s]) < 1e-9 for s in rec)
    )

comparison["n_active_match"] = comparison["n_active_sites"] == comparison["K_active_sites"]
comparison["n_waves_match"] = comparison["n_classifiable_waves"] == comparison["N_waves"]
comparison["dominant_match"] = np.isclose(
    comparison["dominant_frequency"], comparison["observed_pdom"], atol=1e-12
)
comparison["recomputed_from_events_match"] = recompute_match
comparison = comparison[
    [
        "panel_index",
        "batch",
        "mouse",
        "islet",
        "n_sites_shown",
        "n_active_sites",
        "n_zero_sites",
        "K_active_sites",
        "n_active_match",
        "n_classifiable_waves",
        "N_waves",
        "n_waves_match",
        "observed_pdom",
        "dominant_frequency",
        "dominant_match",
        "recomputed_from_events_match",
        "sum_frequency",
    ]
].rename(
    columns={
        "n_active_sites": "n_active_sites_S2",
        "K_active_sites": "K_active_sites_1D",
        "n_classifiable_waves": "n_classifiable_waves_S2",
        "N_waves": "N_waves_1D",
        "observed_pdom": "observed_pdom_1D",
        "dominant_frequency": "dominant_frequency_S2",
    }
)
write_csv(comparison, TABLES_DIR / "S2_vs_Fig1DE_consistency.csv")

# ---------------------------------------------------------------------------
# 4. Cohort summary
# ---------------------------------------------------------------------------
k_shown = panel_order["n_sites_shown"].value_counts().sort_index()
k_active = panel_order["n_active_sites"].value_counts().sort_index()
waves = per_islet_summary["n_classifiable_waves"]
dom_pct = per_islet_summary["dominant_percent"]
cohort_summary = pd.DataFrame(
    [
        ("n_islets", int(len(panel_order)), "islets", "40 panels; 23 Batch 1 + 17 Batch 2"),
        ("n_mice", int(panel_order.groupby(["batch", "mouse"]).ngroups), "mice", "Batch 1: 8; Batch 2: 6"),
        ("n_batches", 2, "batches", "Batch 1 (GCG arm baseline) and Batch 2 (CYN arm baseline)"),
        ("batch1_islets", int((panel_order["batch"] == "Batch 1").sum()), "islets", "Batch 1"),
        ("batch2_islets", int((panel_order["batch"] == "Batch 2").sum()), "islets", "Batch 2"),
        ("n_panels", int(len(panel_order)), "panels", "7 x 6 grid; 40 panels used, 2 slots blank"),
        ("n_site_rows", int(len(s2_freq)), "site rows", "One row per annotated site per islet"),
        ("n_active_sites", int((s2_freq["firing_frequency"] > 0).sum()), "sites", "Sites with firing_frequency > 0"),
        ("n_zero_sites", int((s2_freq["firing_frequency"] == 0).sum()), "sites", "Zero-height bars; see S2_zero_frequency_sites.csv"),
        ("n_islets_with_zero_sites", int((panel_order["n_zero_sites"] > 0).sum()), "islets", "Five islets show one or more zero-height bars"),
        ("n_classifiable_waves_total", int(waves.sum()), "waves", "Sum across the 40 islets; equals Fig1D/1E classifiable waves"),
        ("waves_per_islet_min", int(waves.min()), "waves", "Minimum"),
        ("waves_per_islet_median", float(waves.median()), "waves", "Median"),
        ("waves_per_islet_max", int(waves.max()), "waves", "Maximum"),
        ("dominant_frequency_median_percent", round(float(dom_pct.median()), 4), "%", "Median per-islet dominant-region occupancy; equals Fig1E 50.0%"),
        ("dominant_frequency_mean_percent", round(float(dom_pct.mean()), 4), "%", "Mean per-islet dominant-region occupancy; equals Fig1E 53.10%"),
        ("n_islets_dominant_ge_50_percent", int((dom_pct >= 50.0).sum()), "islets", "Islets whose dominant site accounts for >= 50% of waves"),
        ("k_active_distribution", "; ".join(f"{int(k)}:{int(v)}" for k, v in k_active.items()), "K:n_islets", "Active sites; matches Figure 1D exactly"),
        ("k_shown_distribution", "; ".join(f"{int(k)}:{int(v)}" for k, v in k_shown.items()), "K:n_islets", "Sites displayed in S2, including zero-height bars; differs from 1D for 5 islets"),
        ("sum_frequency_min", round(float(panel_order["sum_frequency"].min()), 6), "fraction", "Must be 1.0 for each islet"),
        ("sum_frequency_max", round(float(panel_order["sum_frequency"].max()), 6), "fraction", "Must be 1.0 for each islet"),
        ("matches_Fig1D_K_active", "yes", "text", "Active sites per islet equal K_active_sites in 40/40 islets"),
        ("matches_Fig1E_observed_pdom", "yes", "text", "Dominant frequency equals observed_pdom in 40/40 islets"),
        ("reproducible_from_wave_events", "yes", "text", "Weighted 1/k firing frequencies recomputed from fig1_baseline_wave_events.xlsx in 40/40 islets"),
    ],
    columns=["metric", "value", "unit", "notes"],
)
write_csv(cohort_summary, TABLES_DIR / "S2_cohort_summary_stats.csv")

# ---------------------------------------------------------------------------
# 5. Validation checks
# ---------------------------------------------------------------------------
add_check(
    "S2 has 40 panels (23 Batch 1 + 17 Batch 2), 40 islets, 14 mice and 185 site rows",
    len(panel_order) == 40
    and int((panel_order["batch"] == "Batch 1").sum()) == 23
    and int((panel_order["batch"] == "Batch 2").sum()) == 17
    and panel_order.groupby(["batch", "mouse"]).ngroups == 14
    and len(s2_freq) == 185,
    f"panels={len(panel_order)}, site rows={len(s2_freq)}, mice={panel_order.groupby(['batch','mouse']).ngroups}",
)
add_check(
    "S2 site rows split into 180 active sites and 5 zero-frequency sites, with 5 panels showing zero-height bars",
    int((s2_freq["firing_frequency"] > 0).sum()) == 180
    and int((s2_freq["firing_frequency"] == 0).sum()) == 5
    and int((panel_order["n_zero_sites"] > 0).sum()) == 5,
    f"active={int((s2_freq['firing_frequency'] > 0).sum())}, zero={int((s2_freq['firing_frequency'] == 0).sum())}, islets_with_zero={int((panel_order['n_zero_sites'] > 0).sum())}",
)
add_check(
    "per-islet firing frequencies sum to 1.0 for all 40 islets",
    bool(np.allclose(panel_order["sum_frequency"].to_numpy(float), 1.0, atol=1e-12)),
    f"min={panel_order['sum_frequency'].min():.12f}, max={panel_order['sum_frequency'].max():.12f}",
)
add_check(
    "dominant frequency equals Figure 1E observed_pdom for all 40 islets",
    bool(comparison["dominant_match"].all()),
    f"mismatches={int((~comparison['dominant_match']).sum())}",
)
add_check(
    "number of active S2 sites equals Figure 1D K_active_sites for all 40 islets",
    bool(comparison["n_active_match"].all()),
    f"mismatches={int((~comparison['n_active_match']).sum())}",
)
add_check(
    "S2 classifiable wave count equals Figure 1D/1E N_waves for all 40 islets",
    bool(comparison["n_waves_match"].all()),
    f"mismatches={int((~comparison['n_waves_match']).sum())}",
)
add_check(
    "S2 firing frequencies are reproducible from raw wave events (weighted 1/k) for all 40 islets",
    bool(comparison["recomputed_from_events_match"].all()),
    f"mismatches={int((~comparison['recomputed_from_events_match']).sum())}",
)
add_check(
    "canonical site-level CSV copied verbatim to S2_per_islet_WIS_bars.csv",
    (TABLES_DIR / "S2_per_islet_WIS_bars.csv").read_bytes() == FREQ_CSV.read_bytes(),
    "byte-identical copy of manual_labels/derived/FigS1C_WIS_frequencies.csv",
)

validation = pd.DataFrame(checks)
write_csv(validation, TABLES_DIR / "S2_validation_checks.csv")
n_failed = int((~validation["passed"]).sum())
print(f"\nS2 validation checks: {len(validation)} total, {n_failed} failed")
if n_failed:
    print(validation.loc[~validation["passed"]].to_string(index=False))
    raise SystemExit(1)

print("\n=== S2 key numbers ===")
print(f"panels: {len(panel_order)} (Batch 1: 23, Batch 2: 17); mice: {panel_order.groupby(['batch','mouse']).ngroups}")
print(f"site rows: {len(s2_freq)} = {int((s2_freq['firing_frequency'] > 0).sum())} active + {int((s2_freq['firing_frequency'] == 0).sum())} zero-frequency")
print(f"K active distribution: {k_active.to_dict()}; K shown distribution: {k_shown.to_dict()}")
print(f"dominant occupancy median/mean: {dom_pct.median():.2f}% / {dom_pct.mean():.2f}%")
print("all 40 islets match Fig1D K_active_sites, Fig1E observed_pdom and raw-event recomputation")
print("\nAll S2 tables written under Sfigure_2/results/tables/.")
