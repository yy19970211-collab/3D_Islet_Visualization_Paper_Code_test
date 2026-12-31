#!/usr/bin/env python3
"""Build the curated statistics tables for Figure 1 (panels 1C, 1D and 1E).

Run (Python with numpy, pandas and scipy):

    python Figure_1/code/make_result_tables.py

The script reads the shared manual-label tables from the top-level
``manual_labels/`` directory, the Figure 1E equal-occupancy null and derived
plotting tables written by ``recompute_fig1_null.py``, and the minimal
``Figure_1/data/Fig1C_wave_windows.tsv`` wave-window index (read-only).  It
writes all statistics and plotting tables to ``Figure_1/results/tables/``.
"""
from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

CODE_DIR = Path(__file__).resolve().parent
FIG_ROOT = CODE_DIR.parent
PKG_ROOT = FIG_ROOT.parent
MANUAL_DERIVED = PKG_ROOT / "manual_labels" / "derived"
MANUAL_SOURCE = PKG_ROOT / "manual_labels" / "source" / "Figure_1"
TABLES_DIR = FIG_ROOT / "results" / "tables"
DATA_DIR = FIG_ROOT / "data"

TABLES_DIR.mkdir(parents=True, exist_ok=True)

EVENTS_XLSX = MANUAL_DERIVED / "fig1_baseline_wave_events.xlsx"
SITE_XLSX = MANUAL_DERIVED / "fig1_site_identity.xlsx"
WIS_COUNTS_CSV = MANUAL_DERIVED / "Fig1B_WIS_counts.csv"
S2_FREQ_CSV = MANUAL_DERIVED / "FigS1C_WIS_frequencies.csv"
LABELS_XLSX = MANUAL_SOURCE / "Figure_1_mannually_labelled.xlsx"
PAGE_INDEX = DATA_DIR / "Fig1C_wave_windows.tsv"

NULL_CSV = TABLES_DIR / "Fig1E_equal_occupancy_null.csv"
PER_ISLET_CSV = TABLES_DIR / "Fig1E_dominant_occupancy_per_islet.csv"
BOXWHISKER_CSV = TABLES_DIR / "Fig1E_dominant_occupancy_boxwhisker_data.csv"

# The equal-occupancy null table is regenerated from the baseline wave events by
# Figure_1/code/recompute_fig1_null.py (B=50,000, seed=20270211, PCG64, one
# independent stream per islet).  The hash below guards against silent drift of
# the canonical null table.
RANDOM_SEED = 20270211
N_NULL_DRAWS = 50000
NULL_TABLE_SHA256 = "5D1F4CEF91771B3172D526061DB40AA552E8975106063B9D92B929211500B7C7"


def write_csv(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=False, encoding="utf-8")
    print(f"wrote {path.relative_to(FIG_ROOT)} ({len(df)} rows)")


def parse_origins(value) -> list[int]:
    """Parse the wave-origin field ('1;3') into a list of site numbers."""
    if pd.isna(value):
        return []
    text = str(value).strip()
    if text in {"", "nan", "None", "r"}:
        return []
    return [int(float(part)) for part in text.replace(";", ",").split(",") if part.strip()]


# ---------------------------------------------------------------------------
# 1. Load canonical inputs
# ---------------------------------------------------------------------------
wis_canon = pd.read_csv(WIS_COUNTS_CSV)
prev = pd.read_csv(NULL_CSV)
_null_sha = hashlib.sha256(NULL_CSV.read_bytes()).hexdigest().upper()
assert _null_sha == NULL_TABLE_SHA256, (
    "Fig1E_equal_occupancy_null.csv does not match the regenerated null table; "
    "run Figure_1/code/recompute_fig1_null.py (seed 20270211, B=50,000) "
    "before this script."
)
events = pd.read_excel(EVENTS_XLSX)
sites = pd.read_excel(SITE_XLSX)
panel2_canon = pd.read_csv(PER_ISLET_CSV)
boxwhisker_canon = pd.read_csv(BOXWHISKER_CSV)
labels = pd.read_excel(LABELS_XLSX)
s2_freq = pd.read_csv(S2_FREQ_CSV)

page_index = pd.read_csv(
    PAGE_INDEX,
    sep="\t",
    header=None,
    names=["page_index", "wave_id"],
)
page_index["page_index"] = page_index["page_index"].astype(int)
page_index[["start_frame", "end_frame"]] = (
    page_index["wave_id"].str.extract(r"wave_(\d+)_(\d+)").astype(int)
)
page_index["n_frames"] = page_index["end_frame"] - page_index["start_frame"] + 1

checks: list[dict] = []


def add_check(name: str, passed: bool, detail: str) -> None:
    checks.append({"check": name, "passed": bool(passed), "detail": detail})


# ---------------------------------------------------------------------------
# 2. Recompute per-islet summaries from the raw wave events
#    (fig1_baseline_wave_events.xlsx: origins separated by ';', round_r = 1 excluded)
# ---------------------------------------------------------------------------
events["origin_sites"] = events["origins"].apply(parse_origins)

event_rows = []
for (batch, mouse, islet), grp in events.groupby(["batch", "mouse", "islet"], sort=False):
    classifiable = grp[grp["round_r"] == 0]
    n_class = len(classifiable)
    counts: dict[int, float] = {}
    for origin_list in classifiable["origin_sites"]:
        if not origin_list:
            continue
        weight = 1.0 / len(origin_list)
        for site in origin_list:
            counts[site] = counts.get(site, 0.0) + weight
    active = {site: w for site, w in counts.items() if w > 0}
    event_rows.append(
        {
            "batch": batch,
            "mouse": mouse,
            "islet": islet,
            "n_events_total": len(grp),
            "n_round_excluded": int(grp["round_r"].sum()),
            "n_classifiable_waves": n_class,
            "n_active_regions_recomputed": len(active),
            "observed_pdom_recomputed": (max(active.values()) / n_class) if active else np.nan,
            "multi_origin_wave_fraction_recomputed": (
                sum(len(x) > 1 for x in classifiable["origin_sites"]) / n_class
                if n_class
                else np.nan
            ),
        }
    )
event_summary = pd.DataFrame(event_rows)

sites_per_islet = (
    sites.groupby(["batch", "mouse", "islet"], as_index=False)
    .agg(n_sites_annotated=("site", "nunique"))
)

per_islet = (
    prev.rename(columns={"instance": "islet"})
    .merge(
        event_summary,
        on=["batch", "mouse", "islet"],
        how="left",
        validate="one_to_one",
    )
    .merge(
        sites_per_islet,
        on=["batch", "mouse", "islet"],
        how="left",
        validate="one_to_one",
    )
)

assert per_islet["n_events_total"].notna().all(), "missing event summaries"
assert per_islet["n_sites_annotated"].notna().all(), "missing site-identity rows"

observed_pct = per_islet["observed_pdom"].to_numpy(float) * 100.0
null_pct = per_islet["null_mean"].to_numpy(float) * 100.0
diff_pp = observed_pct - null_pct
n_islets = len(per_islet)
n_mice = int(per_islet.groupby(["batch", "mouse"]).ngroups)
n_waves_total = int(per_islet["N_waves"].sum())
n_events_total = int(per_islet["n_events_total"].sum())
n_round_excluded = int(per_islet["n_round_excluded"].sum())
n_active_regions_total = int(per_islet["K_active_sites"].sum())

tt = stats.ttest_rel(observed_pct, null_pct)
wilcoxon_exact = stats.wilcoxon(observed_pct, null_pct, method="exact")
wilcoxon_approx = stats.wilcoxon(observed_pct, null_pct, method="approx")
n_obs_gt_null = int((observed_pct > null_pct).sum())
sign_test = stats.binomtest(n_obs_gt_null, n_islets, 0.5, alternative="two-sided")
cohen_dz = float(diff_pp.mean() / diff_pp.std(ddof=1))
se_diff = float(diff_pp.std(ddof=1) / np.sqrt(n_islets))
t_crit = float(stats.t.ppf(0.975, n_islets - 1))
ci_low = float(diff_pp.mean() - t_crit * se_diff)
ci_high = float(diff_pp.mean() + t_crit * se_diff)
exception_rows = per_islet.loc[observed_pct < null_pct, ["batch", "islet"]]
exception_text = (
    "; ".join(f"{r.batch} {r.islet}" for r in exception_rows.itertuples())
    if len(exception_rows)
    else ""
)

# ---------------------------------------------------------------------------
# 3. Plotting tables
# ---------------------------------------------------------------------------
# K distribution recomputed from the baseline events (not from the null table).
region_canon = (
    event_summary["n_active_regions_recomputed"]
    .value_counts()
    .sort_index()
    .rename_axis("K_active_sites")
    .reset_index(name="n_islets")
)
region_canon["K_active_sites"] = region_canon["K_active_sites"].astype(int)
region_canon["n_islets"] = region_canon["n_islets"].astype(int)

# 3.1 Figure 1C representative WIS bar (curated from canonical count table)
wis_body = wis_canon[wis_canon["wis"].str.startswith("WIS ")].copy()
wis_total = wis_canon[wis_canon["wis"] == "total"].iloc[0]
bar_rows = []
for r in wis_body.itertuples(index=False):
    bar_rows.append(
        {
            "region": int(str(r.wis).split()[1]),
            "label": r.wis,
            "weighted_wave_count": float(r.count),
            "fraction_percent": float(r.fraction_percent),
            "n_waves_annotated": int(round(float(wis_total["count"]))),
            "is_total": False,
        }
    )
bar_rows.append(
    {
        "region": "Total",
        "label": "Total",
        "weighted_wave_count": float(wis_total["count"]),
        "fraction_percent": float(wis_total["fraction_percent"]),
        "n_waves_annotated": int(round(float(wis_total["count"]))),
        "is_total": True,
    }
)
wis_bar = pd.DataFrame(bar_rows)
write_csv(wis_bar, TABLES_DIR / "Fig1C_representative_WIS_bar.csv")

# 3.2 Figure 1D K histogram.  The Figure 1E per-islet and box-whisker plotting
# tables are written by recompute_fig1_null.py into the same tables directory.
write_csv(region_canon, TABLES_DIR / "Fig1D_region_count_histogram.csv")

# ---------------------------------------------------------------------------
# 4. Statistics tables
# ---------------------------------------------------------------------------
# 4.1 Cohort and batch summary
def cohort_row(frame: pd.DataFrame, ev: pd.DataFrame, batch_label: str, arm: str) -> dict:
    obs = frame["observed_pdom"].to_numpy(float) * 100.0
    nul = frame["null_mean"].to_numpy(float) * 100.0
    return {
        "batch": batch_label,
        "arm": arm,
        "n_islets": int(len(frame)),
        "n_mice": int(frame.groupby(["batch", "mouse"]).ngroups) if batch_label == "Total" else int(frame.groupby("mouse").ngroups),
        "n_events_total": int(len(ev)),
        "n_round_excluded": int(ev["round_r"].sum()),
        "n_classifiable_waves": int(len(ev) - ev["round_r"].sum()),
        "n_active_regions": int(frame["K_active_sites"].sum()),
        "observed_dominant_median_percent": round(float(np.median(obs)), 4),
        "null_dominant_median_percent": round(float(np.median(nul)), 4),
        "observed_dominant_mean_percent": round(float(obs.mean()), 4),
        "null_dominant_mean_percent": round(float(nul.mean()), 4),
    }


cohort_rows = []
for batch, arm in (("Batch 1", "GCG"), ("Batch 2", "CYN")):
    frame = per_islet[per_islet["batch"] == batch]
    ev = events[events["batch"] == batch]
    cohort_rows.append(cohort_row(frame, ev, batch, arm))
cohort_rows.append(cohort_row(per_islet, events, "Total", "All (GCG + CYN)"))
cohort_summary = pd.DataFrame(cohort_rows)
write_csv(cohort_summary, TABLES_DIR / "Fig1_cohort_summary.csv")

# 4.2 Overall summary metrics
summary_rows = [
    ("n_islets", n_islets, "islets", "Baseline 10G recordings; Figure 1D/1E"),
    ("n_mice", n_mice, "mice", "Batch 1: 8 mice; Batch 2: 6 mice"),
    ("n_batches", 2, "batches", "Batch 1 = 23 islets/8 mice; Batch 2 = 17 islets/6 mice"),
    ("batch1_islets", 23, "islets", "GCG arm baseline recordings (Batch 1)"),
    ("batch1_mice", 8, "mice", "Batch 1"),
    ("batch2_islets", 17, "islets", "CYN arm baseline recordings (Batch 2)"),
    ("batch2_mice", 6, "mice", "Batch 2"),
    ("total_wave_events", n_events_total, "waves", "All annotated baseline wave events"),
    ("round_initiation_waves_excluded", n_round_excluded, "waves", "Round-activation (r) waves excluded from origin counts"),
    ("classifiable_waves", n_waves_total, "waves", "Denominator for occupancy; equals sum of N_waves"),
    (
        "classifiable_waves_per_islet_min",
        int(per_islet["N_waves"].min()),
        "waves",
        "Minimum across the 40 islets",
    ),
    (
        "classifiable_waves_per_islet_median",
        float(per_islet["N_waves"].median()),
        "waves",
        "Median across the 40 islets",
    ),
    (
        "classifiable_waves_per_islet_max",
        int(per_islet["N_waves"].max()),
        "waves",
        "Maximum across the 40 islets",
    ),
    ("active_initiation_regions_total", n_active_regions_total, "regions", "Sum of K_active_sites across islets"),
    (
        "recurrent_regions_per_islet_min",
        int(per_islet["K_active_sites"].min()),
        "regions",
        "K_active_sites",
    ),
    (
        "recurrent_regions_per_islet_mean",
        round(float(per_islet["K_active_sites"].mean()), 4),
        "regions",
        "K_active_sites",
    ),
    (
        "recurrent_regions_per_islet_max",
        int(per_islet["K_active_sites"].max()),
        "regions",
        "K_active_sites",
    ),
    (
        "recurrent_regions_distribution",
        "; ".join(
            f"{int(k)}:{int(v)}"
            for k, v in per_islet["K_active_sites"].value_counts().sort_index().items()
        ),
        "K:n_islets",
        "Matches Figure 1D bars",
    ),
    (
        "observed_dominant_occupancy_median_percent",
        round(float(np.median(observed_pct)), 4),
        "%",
        "Final Figure 1E label: 50.0%",
    ),
    (
        "observed_dominant_occupancy_mean_percent",
        round(float(observed_pct.mean()), 4),
        "%",
        "Group mean; drawn as horizontal bar in the older plot_Fig1C_submission.py",
    ),
    (
        "null_dominant_occupancy_median_percent",
        round(float(np.median(null_pct)), 4),
        "%",
        "Final Figure 1E label: 30.5%",
    ),
    (
        "null_dominant_occupancy_mean_percent",
        round(float(null_pct.mean()), 4),
        "%",
        "Group mean; equal-occupancy null mean across islets",
    ),
    (
        "mean_paired_difference",
        round(float(diff_pp.mean()), 4),
        "percentage points",
        "Observed minus equal-occupancy null",
    ),
    (
        "median_paired_difference",
        round(float(np.median(diff_pp)), 4),
        "percentage points",
        "Observed minus equal-occupancy null",
    ),
    ("mean_difference_95ci_low", round(ci_low, 4), "percentage points", "Paired t 95% CI"),
    ("mean_difference_95ci_high", round(ci_high, 4), "percentage points", "Paired t 95% CI"),
    ("cohens_dz", round(cohen_dz, 4), "SD units", "Paired effect size: mean(diff)/SD(diff)"),
    ("n_islets_observed_gt_null", n_obs_gt_null, "islets", f"{n_obs_gt_null}/{n_islets}"),
    ("n_islets_observed_lt_null", n_islets - n_obs_gt_null, "islets", f"Exception: {exception_text}"),
    ("observed_lt_null_islet", exception_text, "islet", "Only islet with observed < null mean"),
    (
        "n_islets_mc_one_sided_p_lt_0_05",
        int((per_islet["p_one_sided"] < 0.05).sum()),
        "islets",
        "Per-islet one-sided Monte-Carlo p (regenerated equal-occupancy null; 50,000 draws, seed 20270211)",
    ),
    (
        "n_islets_mc_one_sided_p_lt_0_01",
        int((per_islet["p_one_sided"] < 0.01).sum()),
        "islets",
        "Per-islet one-sided Monte-Carlo p",
    ),
    (
        "multi_origin_wave_fraction_median",
        round(float(per_islet["multi_wave_fraction"].median()), 4),
        "fraction",
        "Median per-islet fraction of multi-origin waves",
    ),
    (
        "multi_origin_wave_fraction_mean",
        round(float(per_islet["multi_wave_fraction"].mean()), 4),
        "fraction",
        "Mean per-islet fraction of multi-origin waves",
    ),
    ("null_model_draws", N_NULL_DRAWS, "draws", "Equal-occupancy null draws; regenerated by Figure_1/code/recompute_fig1_null.py"),
    ("null_model_seed", RANDOM_SEED, "seed", "Equal-occupancy null seed (20270211); regenerated by Figure_1/code/recompute_fig1_null.py"),
    ("primary_test", "two-sided paired t-test", "test", "Final Figure 1E displays P < 0.001"),
    ("p_value_paired_t", float(tt.pvalue), "p", "Exact two-sided paired t-test p value"),
    ("p_value_wilcoxon_exact", float(wilcoxon_exact.pvalue), "p", "Sensitivity; exact Wilcoxon signed-rank"),
    ("p_value_sign_test", float(sign_test.pvalue), "p", "Sensitivity; exact binomial sign test"),
]
summary_stats = pd.DataFrame(summary_rows, columns=["metric", "value", "unit", "notes"])
write_csv(summary_stats, TABLES_DIR / "Fig1D_1E_summary_stats.csv")

# 4.3 Paired tests
paired_tests = pd.DataFrame(
    [
        {
            "test": "Paired t-test (two-sided)",
            "comparison": "observed vs equal-occupancy null dominant-region occupancy (%)",
            "n_islets": n_islets,
            "statistic": float(tt.statistic),
            "df": int(tt.df),
            "p_value": float(tt.pvalue),
            "alternative": "two-sided",
            "notes": (
                "Primary test; final Figure 1E displays P < 0.001. "
                f"Mean difference {diff_pp.mean():.2f} pp (95% CI {ci_low:.2f} to {ci_high:.2f}); "
                f"Cohen's d_z = {cohen_dz:.2f}."
            ),
        },
        {
            "test": "Wilcoxon signed-rank (two-sided, exact)",
            "comparison": "observed vs equal-occupancy null dominant-region occupancy (%)",
            "n_islets": n_islets,
            "statistic": float(wilcoxon_exact.statistic),
            "df": pd.NA,
            "p_value": float(wilcoxon_exact.pvalue),
            "alternative": "two-sided",
            "notes": (
                "Sensitivity analysis; no zero differences and no ties. "
                f"Approximate-method p = {wilcoxon_approx.pvalue:.3e}."
            ),
        },
        {
            "test": "Exact binomial sign test (two-sided)",
            "comparison": "observed > null (islet count)",
            "n_islets": n_islets,
            "statistic": n_obs_gt_null,
            "df": pd.NA,
            "p_value": float(sign_test.pvalue),
            "alternative": "two-sided",
            "notes": (
                f"{n_obs_gt_null}/{n_islets} islets observed > null; "
                f"exception {exception_text}; null probability 0.5."
            ),
        },
    ]
)
paired_tests["df"] = pd.array([int(tt.df), pd.NA, pd.NA], dtype="Int64")
write_csv(paired_tests, TABLES_DIR / "Fig1D_1E_paired_tests.csv")

# 4.4 Region-count statistics for Figure 1D
region_stats = region_canon.copy()
region_stats["percent_of_islets"] = region_stats["n_islets"] / region_stats["n_islets"].sum() * 100.0
region_stats["cumulative_n_islets"] = region_stats["n_islets"].cumsum()
region_stats["cumulative_percent"] = region_stats["percent_of_islets"].cumsum()
region_stats = region_stats.round(
    {"percent_of_islets": 4, "cumulative_percent": 4}
)
write_csv(region_stats, TABLES_DIR / "Fig1D_region_count_stats.csv")

# 4.5 Per-islet statistics table
per_islet_stats = pd.DataFrame(
    {
        "batch": per_islet["batch"],
        "mouse": per_islet["mouse"].astype(int),
        "islet": per_islet["islet"],
        "N_waves": per_islet["N_waves"].astype(int),
        "n_events_total": per_islet["n_events_total"].astype(int),
        "n_round_excluded": per_islet["n_round_excluded"].astype(int),
        "K_active_sites": per_islet["K_active_sites"].astype(int),
        "n_sites_annotated": per_islet["n_sites_annotated"].astype(int),
        "observed_pdom": per_islet["observed_pdom"].round(6),
        "observed_percent": (per_islet["observed_pdom"] * 100.0).round(4),
        "null_mean": per_islet["null_mean"].round(6),
        "null_percent": (per_islet["null_mean"] * 100.0).round(4),
        "null_lo_percent": (per_islet["null_lo"] * 100.0).round(4),
        "null_hi_percent": (per_islet["null_hi"] * 100.0).round(4),
        "difference_pp": diff_pp.round(4),
        "p_one_sided": per_islet["p_one_sided"],
        "multi_wave_fraction": per_islet["multi_wave_fraction"].round(6),
        "observed_gt_null": observed_pct > null_pct,
    }
)
write_csv(per_islet_stats, TABLES_DIR / "Fig1D_1E_per_islet_stats.csv")

# 4.6 Representative islet WIS bar (Figure 1C) statistics
label_counts: dict[int, float] = {}
n_labeled = len(labels)
n_single = 0
n_multi = 0
max_origins = 0
for value in labels.iloc[:, 1]:
    origin_sites = [int(x.strip()) for x in str(value).split(",")]
    max_origins = max(max_origins, len(origin_sites))
    n_single += int(len(origin_sites) == 1)
    n_multi += int(len(origin_sites) > 1)
    for site in origin_sites:
        label_counts[site] = label_counts.get(site, 0.0) + 1.0 / len(origin_sites)
label_order = sorted(label_counts)
label_fractions = {site: label_counts[site] / n_labeled * 100.0 for site in label_order}
entropy = float(
    -sum((label_counts[s] / n_labeled) * np.log(label_counts[s] / n_labeled) for s in label_order)
)
max_entropy = float(np.log(len(label_order)))
canon_counts = {
    int(str(r.wis).split()[1]): float(r.count) for r in wis_body.itertuples(index=False)
}
canon_fractions = {
    int(str(r.wis).split()[1]): float(r.fraction_percent) for r in wis_body.itertuples(index=False)
}
representative_stats = pd.DataFrame(
    [
        ("source_recording", "demo recording (3G 10min 10G 1hour 5; 4200-frame stack)", "text", "Independent representative recording; not part of the 40-islet baseline cohort"),
        ("n_wave_windows_in_stack", int(len(page_index)), "waves", "page_index.txt lists 115 wave windows in the demo stack"),
        ("n_waves_annotated", n_labeled, "waves", "Rows in mannually_labelled.xlsx; denominator of the WIS bar"),
        ("n_waves_unannotated", int(len(page_index) - n_labeled), "waves", "Wave windows not present in the 112-wave manual annotation"),
        ("n_recurrent_regions", len(label_order), "regions", "Six labeled initiation regions (WIS 1-6)"),
        ("n_single_origin_waves", n_single, "waves", "Wave assigned to one initiation region"),
        ("n_multi_origin_waves", n_multi, "waves", "Wave assigned to two initiation regions (1/2 weight each)"),
        ("multi_origin_wave_percent", round(n_multi / n_labeled * 100.0, 4), "%", "30/112 = 26.79%"),
        ("max_origins_per_wave", max_origins, "origins", "Maximum number of origin regions in a wave"),
        ("total_weighted_waves", round(sum(label_counts.values()), 4), "waves", "Should equal the 112 annotated waves"),
        ("dominant_region", int(max(label_order, key=lambda s: label_counts[s])), "region", "Region 1"),
        ("dominant_weighted_wave_count", float(label_counts[1]), "waves", "50.0 weighted waves (44.6% of 112)"),
        ("dominant_occupancy_percent", round(label_fractions[1], 4), "%", "Final Figure 1C bar label: 44.6%"),
        ("weighted_occupancy_entropy", round(entropy, 4), "nats", "Shannon entropy of the 6-region occupancy distribution"),
        ("weighted_occupancy_entropy_normalized", round(entropy / max_entropy, 4), "fraction of log(6)", "1.0 = perfectly equal occupancy"),
        ("in_40_islet_baseline_cohort", "no", "text", "Representative islet is separate from the 40-islet cohort used in 1D/1E"),
    ],
    columns=["metric", "value", "unit", "notes"],
)
write_csv(representative_stats, TABLES_DIR / "Fig1C_representative_WIS_stats.csv")

# 4.7 Representative islet cohort check (document the 1B/1C vs 1D/1E split)
k6 = per_islet.loc[per_islet["K_active_sites"] == 6, ["batch", "islet", "observed_pdom"]]
k6_values = ", ".join(f"{v * 100:.2f}" for v in k6["observed_pdom"].sort_values())
cohort_check = pd.DataFrame(
    [
        {
            "check": "Classifiable waves",
            "representative_value": str(n_labeled),
            "baseline_40_islet_reference": f"{int(per_islet['N_waves'].min())}-{int(per_islet['N_waves'].max())} (median {float(per_islet['N_waves'].median()):.1f})",
            "overlap": "outside baseline range",
            "interpretation": "Representative demo recording has more waves than any of the 40 baseline islets (max 76).",
        },
        {
            "check": "Recurrent initiation regions",
            "representative_value": str(len(label_order)),
            "baseline_40_islet_reference": "2-7 (K=6 in 7 islets)",
            "overlap": "within baseline range",
            "interpretation": "K=6 alone does not identify a baseline islet.",
        },
        {
            "check": "Dominant-region occupancy (%)",
            "representative_value": f"{label_fractions[1]:.2f}",
            "baseline_40_islet_reference": f"K=6 baseline islets: {k6_values}",
            "overlap": "no match",
            "interpretation": "44.64% does not equal the dominant occupancy of any K=6 baseline islet, supporting an independent representative recording.",
        },
        {
            "check": "Included in the 40-islet baseline cohort",
            "representative_value": "no",
            "baseline_40_islet_reference": "40 islets / 14 mice",
            "overlap": "not applicable",
            "interpretation": "1B/1C show the demo recording; 1D/1E and S2 use the 40-islet baseline cohort.",
        },
    ]
)
write_csv(cohort_check, TABLES_DIR / "Fig1C_representative_cohort_check.csv")

# ---------------------------------------------------------------------------
# 5. Consistency / validation checks (main figure + cross-checks to S1/S2)
# ---------------------------------------------------------------------------
# 5.1 Cohort structure
add_check(
    "baseline cohort = 40 islets / 14 mice (Batch 1: 23 islets/8 mice; Batch 2: 17 islets/6 mice)",
    n_islets == 40
    and n_mice == 14
    and per_islet.loc[per_islet["batch"] == "Batch 1"].shape[0] == 23
    and per_islet.loc[per_islet["batch"] == "Batch 1", "mouse"].nunique() == 8
    and per_islet.loc[per_islet["batch"] == "Batch 2"].shape[0] == 17
    and per_islet.loc[per_islet["batch"] == "Batch 2", "mouse"].nunique() == 6,
    f"n_islets={n_islets}, n_mice={n_mice} (batch-mouse pairs)",
)
# 5.2 Wave events
add_check(
    "event counts: 1582 total, 10 round-activation excluded, 1572 classifiable",
    n_events_total == 1582 and n_round_excluded == 10 and n_waves_total == 1572,
    f"events={n_events_total}, round={n_round_excluded}, classifiable={n_waves_total}",
)
add_check(
    "sum of per-islet N_waves equals classifiable wave events (1572)",
    n_waves_total == int(event_summary["n_classifiable_waves"].sum()) == 1572,
    f"sum(N_waves)={n_waves_total}; sum(classifiable events)={int(event_summary['n_classifiable_waves'].sum())}",
)
add_check(
    "per-islet N_waves equals classifiable event count for all 40 islets",
    bool((per_islet["N_waves"] == per_islet["n_classifiable_waves"]).all()),
    f"mismatches={(per_islet['N_waves'] != per_islet['n_classifiable_waves']).sum()}",
)
add_check(
    "all baseline events are 10G",
    bool((events["condition"] == "10G").all()),
    f"conditions={events['condition'].value_counts().to_dict()}",
)
add_check(
    "non-round wave events all have at least one origin region",
    bool((events.loc[events["round_r"] == 0, "origin_sites"].apply(len) > 0).all()),
    f"empty non-round origin lists={(events.loc[events['round_r'] == 0, 'origin_sites'].apply(len) == 0).sum()}",
)

# 5.3 Recomputed per-islet metrics vs canonical tables
add_check(
    "K_active_sites matches number of active (nonzero-weight) regions recomputed from wave events for all 40 islets",
    bool((per_islet["K_active_sites"] == per_islet["n_active_regions_recomputed"]).all()),
    f"mismatches={(per_islet['K_active_sites'] != per_islet['n_active_regions_recomputed']).sum()}",
)
add_check(
    "observed_pdom matches max weighted region occupancy recomputed from wave events for all 40 islets",
    bool(
        np.allclose(
            per_islet["observed_pdom"].to_numpy(float),
            per_islet["observed_pdom_recomputed"].to_numpy(float),
            atol=1e-12,
        )
    ),
    f"max abs diff={np.abs(per_islet['observed_pdom'] - per_islet['observed_pdom_recomputed']).max():.2e}",
)
add_check(
    "Fig1D region-count CSV matches K_active_sites distribution in Fig1E_equal_occupancy_null.csv",
    bool(
        region_canon.set_index("K_active_sites")["n_islets"].equals(
            per_islet["K_active_sites"].value_counts().sort_index().rename_axis("K_active_sites")
        )
    ),
    f"canonical counts={region_canon.set_index('K_active_sites')['n_islets'].to_dict()}",
)
add_check(
    "Fig1E per-islet plotting CSV matches Fig1E_equal_occupancy_null.csv (observed and null)",
    bool(
        np.allclose(
            panel2_canon.sort_values(["batch", "instance"])["observed_percent"].to_numpy(float),
            (per_islet.sort_values(["batch", "islet"])["observed_pdom"].to_numpy(float) * 100.0),
            atol=1e-10,
        )
        and np.allclose(
            panel2_canon.sort_values(["batch", "instance"])["null_percent"].to_numpy(float),
            (per_islet.sort_values(["batch", "islet"])["null_mean"].to_numpy(float) * 100.0),
            atol=1e-10,
        )
    ),
    "40 rows; observed/null percentages match to 1e-10",
)
box_merge = panel2_canon.merge(
    boxwhisker_canon,
    on=["batch", "instance"],
    how="outer",
    suffixes=("_panel2", "_boxwhisker"),
    validate="one_to_one",
)
add_check(
    "box-whisker plotting CSV matches panel2 CSV within 2-decimal rounding (<=0.005 percentage points)",
    bool(
        np.abs(box_merge["observed_percent"] - box_merge["observed_pct"]).max() <= 0.005
        and np.abs(box_merge["null_percent"] - box_merge["equal_occupancy_pct"]).max() <= 0.005
    ),
    f"max diffs: observed={np.abs(box_merge['observed_percent'] - box_merge['observed_pct']).max():.5f}, null={np.abs(box_merge['null_percent'] - box_merge['equal_occupancy_pct']).max():.5f}",
)

# 5.4 Figure 1C representative WIS bar vs manual labels
add_check(
    "Fig1C WIS bar counts match weighted manual labels in manual_labels/source/Figure_1/Figure_1_mannually_labelled.xlsx",
    bool(
        all(abs(label_counts[s] - canon_counts.get(s, np.nan)) < 1e-12 for s in label_order)
        and abs(sum(label_counts.values()) - float(wis_total["count"])) < 1e-12
    ),
    f"label counts={ {s: label_counts[s] for s in label_order} }; canonical counts={canon_counts}",
)
add_check(
    "Fig1C WIS bar fractions sum to 100% and equal canonical fractions",
    bool(
        abs(sum(canon_fractions.values()) - 100.0) < 1e-9
        and all(abs(label_fractions[s] - canon_fractions[s]) < 0.005 for s in label_order)
    ),
    f"canonical fractions={canon_fractions}",
)
add_check(
    "Representative 112-wave manual labels: 112 waves, 30 multi-origin waves, max 2 origins",
    n_labeled == 112 and n_multi == 30 and max_origins == 2,
    f"n_labeled={n_labeled}, single={n_single}, multi={n_multi}, max_origins={max_origins}",
)
add_check(
    "Fig1C representative islet is outside the 40-islet baseline cohort (112 waves > max 76; 44.64% not a K=6 baseline dominant occupancy)",
    bool(
        n_labeled > int(per_islet["N_waves"].max())
        and all(abs(label_fractions[1] - v * 100.0) > 0.1 for v in k6["observed_pdom"])
    ),
    f"representative waves={n_labeled}, baseline max={int(per_islet['N_waves'].max())}; representative dominant={label_fractions[1]:.2f}%, K=6 baseline={k6_values}",
)

# 5.5 Wave-window coverage for the representative recording
add_check(
    "wave-window index has 115 windows; 112 are annotated, 3 are unannotated",
    len(page_index) == 115
    and page_index["wave_id"].is_unique
    and (len(page_index) - n_labeled) == 3,
    f"n_windows={len(page_index)}; annotated={n_labeled}; unannotated={len(page_index) - n_labeled}",
)

# 5.6 Cross-checks to Sfigure_2 (40-islet per-islet WIS bars)
s2_groups = list(s2_freq.groupby(["batch", "mouse", "islet"], sort=False))
s2_summary = (
    s2_freq.groupby(["batch", "mouse", "islet"], sort=False)
    .agg(
        n_sites_shown=("site", "nunique"),
        n_active_sites=("firing_frequency", lambda x: int((x > 0).sum())),
        n_zero_sites=("firing_frequency", lambda x: int((x == 0).sum())),
        s2_classifiable_waves=("n_classifiable_waves", "first"),
        sum_frequency=("firing_frequency", "sum"),
        dominant_frequency=("firing_frequency", "max"),
    )
    .reset_index()
)
s2_summary["panel_index"] = np.arange(1, len(s2_summary) + 1)
s2_merge = per_islet.merge(
    s2_summary,
    on=["batch", "mouse", "islet"],
    how="left",
    validate="one_to_one",
)

# recompute S2 frequencies from raw wave events and compare with S2 table
recomputed_freq: dict[tuple[str, str, str], dict[int, float]] = {}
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
    recomputed_freq[(batch, mouse, islet)] = {
        site: value / n_class for site, value in counts.items() if value > 0
    }

freq_mismatch = 0
for (batch, mouse, islet), grp in s2_groups:
    s2_nonzero = {
        int(r.site): float(r.firing_frequency)
        for r in grp.itertuples(index=False)
        if float(r.firing_frequency) > 0
    }
    rec = recomputed_freq.get((batch, mouse, islet), {})
    if set(s2_nonzero) != set(rec) or not all(
        abs(s2_nonzero[s] - rec[s]) < 1e-9 for s in rec
    ):
        freq_mismatch += 1

add_check(
    "S2 has 40 islet panels (23 Batch 1 + 17 Batch 2) and 185 site rows (180 active + 5 zero-frequency)",
    len(s2_groups) == 40
    and len(s2_freq) == 185
    and int(s2_summary["n_active_sites"].sum()) == 180
    and int(s2_summary["n_zero_sites"].sum()) == 5,
    f"panels={len(s2_groups)}, site rows={len(s2_freq)}, active={int(s2_summary['n_active_sites'].sum())}, zero={int(s2_summary['n_zero_sites'].sum())}",
)
add_check(
    "S2 per-islet firing frequencies are reproducible from raw wave events (weighted 1/k) for all 40 islets",
    freq_mismatch == 0,
    f"mismatched islets={freq_mismatch}",
)
add_check(
    "S2 per-islet frequencies sum to 1.0 and match Fig1E observed_pdom and Fig1D K_active_sites",
    bool(
        np.allclose(s2_summary["sum_frequency"].to_numpy(float), 1.0, atol=1e-12)
        and np.allclose(
            s2_merge["dominant_frequency"].to_numpy(float),
            s2_merge["observed_pdom"].to_numpy(float),
            atol=1e-12,
        )
        and (s2_merge["n_active_sites"].to_numpy(int) == s2_merge["K_active_sites"].to_numpy(int)).all()
        and (s2_merge["s2_classifiable_waves"].to_numpy(int) == s2_merge["N_waves"].to_numpy(int)).all()
    ),
    "sum_frequency=1 for all 40; dominant == observed_pdom; active sites == K_active_sites; N_waves match",
)

validation = pd.DataFrame(checks)
write_csv(validation, TABLES_DIR / "Fig1_validation_checks.csv")
n_failed = int((~validation["passed"]).sum())
print(f"\nValidation checks: {len(validation)} total, {n_failed} failed")
if n_failed:
    print(validation.loc[~validation["passed"]].to_string(index=False))
    raise SystemExit(1)

# ---------------------------------------------------------------------------
# 6. Console summary (key numbers for the builder report)
# ---------------------------------------------------------------------------
print("\n=== Figure 1 key numbers ===")
print(f"cohort: {n_islets} islets / {n_mice} mice (Batch 1: 23/8; Batch 2: 17/6)")
print(f"wave events: {n_events_total} total, {n_round_excluded} round-excluded, {n_waves_total} classifiable")
print(f"K_active_sites distribution: {per_islet['K_active_sites'].value_counts().sort_index().to_dict()}")
print(f"observed dominant median/mean: {np.median(observed_pct):.2f}% / {observed_pct.mean():.2f}%")
print(f"null dominant median/mean:     {np.median(null_pct):.2f}% / {null_pct.mean():.2f}%")
print(f"observed > null: {n_obs_gt_null}/{n_islets} (exception: {exception_text})")
print(f"paired t: t={tt.statistic:.4f}, df={int(tt.df)}, p={tt.pvalue:.3e}")
print(f"Wilcoxon exact p={wilcoxon_exact.pvalue:.3e}; sign test p={sign_test.pvalue:.3e}")
print(f"mean difference: {diff_pp.mean():.2f} pp (95% CI {ci_low:.2f} to {ci_high:.2f}); Cohen's d_z={cohen_dz:.2f}")
print(f"representative islet: {n_labeled} waves, {len(label_order)} regions, dominant {label_fractions[1]:.2f}%, {n_multi} multi-origin waves")
print("\nAll tables written under results/tables/.")
