#!/usr/bin/env python3
"""Regenerate the Figure 1E equal-occupancy null from the baseline wave events.

Null model
----------
For every classifiable baseline wave (``round_r == 0``) with ``m`` origin
regions, draw ``m`` distinct active regions uniformly without replacement from
that islet's ``K = K_active_sites`` active regions, assign weight ``1/m`` to
each drawn region (regions may be reused across waves), accumulate site
weights, and define the draw's dominant occupancy as
``max_site_weight / n``, where ``n`` is the number of classifiable waves of the
islet.  Repeat ``B`` times.  The one-sided Monte-Carlo p value is
``(#{null >= observed} + 1) / (B + 1)``.

Configuration
-------------
* B = 50,000 draws
* seed = 20270211
* RNG = ``numpy.random.default_rng`` (PCG64)
* independent stream per islet: ``SeedSequence(seed).spawn(n_islets)``, one
  child stream per islet in baseline-event islet order
* waves processed in baseline file order (``round_r == 0``)
* for a wave with ``m < K``: draw ``U ~ Uniform(0,1)`` of shape ``(B, K)`` and
  select the ``m`` sites with the smallest ``U``
  (``np.argpartition(U, m-1, axis=1)[:, :m]``); when ``m == K`` all sites are
  selected
* null distribution: dominant occupancy per draw; ``null_mean`` is the mean of
  those B occupancies, ``null_lo`` / ``null_hi`` are the 2.5th and 97.5th
  percentiles (``numpy.quantile``, ``method="linear"``)
* observed weighting is evaluated exactly in sixths (all baseline waves have
  m in {1, 2, 3}) so that ``#{null >= observed}`` is free of floating-point
  tie ambiguity

Inputs
------
* ``Simplified_Code_SI/manual_labels/derived/fig1_baseline_wave_events.xlsx``

Outputs (under ``Figure_1/results/tables/``)
--------------------------------------------
* ``Fig1E_equal_occupancy_null.csv``
* ``Fig1E_equal_occupancy_null_qc.json``
* ``Fig1E_dominant_occupancy_per_islet.csv``
* ``Fig1E_dominant_occupancy_boxwhisker_data.csv``

Usage
-----
    python Figure_1/code/recompute_fig1_null.py
"""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
CODE_DIR = Path(__file__).resolve().parent
FIG_ROOT = CODE_DIR.parent
PKG_ROOT = FIG_ROOT.parent

EVENTS_XLSX = PKG_ROOT / "manual_labels" / "derived" / "fig1_baseline_wave_events.xlsx"
TABLES_DIR = FIG_ROOT / "results" / "tables"

NULL_CSV = TABLES_DIR / "Fig1E_equal_occupancy_null.csv"
QC_JSON = TABLES_DIR / "Fig1E_equal_occupancy_null_qc.json"
PER_ISLET_CSV = TABLES_DIR / "Fig1E_dominant_occupancy_per_islet.csv"
BOXWHISKER_CSV = TABLES_DIR / "Fig1E_dominant_occupancy_boxwhisker_data.csv"

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
SEED = 20270211
B_DRAWS = 50_000
RNG_NAME = "numpy.random.default_rng (PCG64)"
RNG_STREAMS = (
    "numpy.random.SeedSequence(seed).spawn(n_islets); one independent child "
    "stream per islet, assigned in baseline-event islet order"
)
WAVE_ORDER = "fig1_baseline_wave_events.xlsx rows with round_r == 0, in file order"
SAMPLING = (
    "for each classifiable wave with m origins, sample m distinct active "
    "regions uniformly without replacement from the islet's K_active_sites "
    "(weight 1/m per origin; regions reusable across waves); per draw, "
    "dominant occupancy = max site weight / n"
)
DRAW_ALGORITHM = (
    "for a wave with m < K: U = rng.random((B, K)); selected sites = "
    "np.argpartition(U, m-1, axis=1)[:, :m] (m smallest uniforms), an exact "
    "uniform m-subset without replacement; weights accumulated as integer "
    "multiples of 1/L where L=lcm(m values)=6; when m == K all K sites are "
    "selected without consuming the stream"
)
QUANTILE_METHOD = "linear"
QUANTILE_LEVELS = [0.025, 0.975]
P_FORMULA = "(#{null_draw >= observed} + 1) / (B + 1)"
COLUMNS_GENERATED = ["null_mean", "null_lo", "null_hi", "delta_obs_null", "p_one_sided"]
NON_NULL_COLUMNS = [
    "batch",
    "mouse",
    "instance",
    "N_waves",
    "K_active_sites",
    "observed_pdom",
    "multi_wave_fraction",
]
NULL_COLUMNS = [
    "batch",
    "mouse",
    "instance",
    "N_waves",
    "K_active_sites",
    "observed_pdom",
    "null_mean",
    "null_lo",
    "null_hi",
    "delta_obs_null",
    "p_one_sided",
    "multi_wave_fraction",
]


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def parse_origins(value: object) -> list[int]:
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return []
    if isinstance(value, (int, np.integer)):
        return [int(value)]
    text = str(value).strip()
    if text in {"", "nan", "None", "r"}:
        return []
    return [int(float(part)) for part in text.replace(";", ",").split(",") if part.strip()]


def write_csv_lf(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=False, lineterminator="\n")


# ---------------------------------------------------------------------------
# Observed columns and per-islet specifications from the baseline events
# ---------------------------------------------------------------------------
def build_current_and_specs(events: pd.DataFrame):
    """Return (current table, per-islet specs, L) recomputed from the events."""
    classifiable = events.loc[events["round_r"] == 0].copy()
    classifiable["origin_sites"] = classifiable["origins"].apply(parse_origins)

    groups: dict[tuple[str, int, str], list[list[int]]] = {}
    for (batch, mouse, islet), grp in classifiable.groupby(
        ["batch", "mouse", "islet"], sort=False
    ):
        groups[(str(batch), int(mouse), str(islet))] = [
            list(x) for x in grp["origin_sites"]
        ]

    all_m = sorted({len(ol) for waves in groups.values() for ol in waves})
    if not all_m or any(m <= 0 for m in all_m):
        raise ValueError(f"invalid origin counts: {all_m}")
    L = math.lcm(*all_m)

    rows = []
    specs = []
    for key, waves in groups.items():
        n = len(waves)
        site_weight: dict[int, int] = {}
        site_weight_float: dict[int, float] = {}
        multi = 0
        for origins in waves:
            m = len(origins)
            if m == 0:
                raise ValueError(f"empty origin list in {key}")
            weight = L // m
            weight_float = 1.0 / m
            if m > 1:
                multi += 1
            for site in origins:
                site_weight[int(site)] = site_weight.get(int(site), 0) + weight
                site_weight_float[int(site)] = site_weight_float.get(int(site), 0.0) + weight_float
        active = sorted(site_weight)
        K = len(active)
        obs_count = max(site_weight.values())
        # Upstream observed occupancy is the maximum summed 1/k weight divided
        # by n; keep that float expression (differs from obs_count/(L*n) by at
        # most 1 ulp).  obs_count (exact sixths) is used for the p-value count.
        obs = float(max(site_weight_float.values()) / n)
        rows.append(
            {
                "batch": key[0],
                "mouse": key[1],
                "instance": key[2],
                "N_waves": n,
                "K_active_sites": K,
                "observed_pdom": obs,
                "multi_wave_fraction": multi / n,
            }
        )
        specs.append(
            {
                "batch": key[0],
                "mouse": key[1],
                "instance": key[2],
                "n": n,
                "K": K,
                "active_sites": active,
                "waves": waves,
                "observed_count": obs_count,
                "observed_pdom": obs,
            }
        )

    if len(rows) != 40:
        raise ValueError(f"expected 40 islets, got {len(rows)}")

    current = pd.DataFrame(rows)
    current["null_mean"] = np.nan
    current["null_lo"] = np.nan
    current["null_hi"] = np.nan
    current["delta_obs_null"] = np.nan
    current["p_one_sided"] = np.nan
    current = current[NULL_COLUMNS]
    return current, specs, L


# ---------------------------------------------------------------------------
# Monte-Carlo null
# ---------------------------------------------------------------------------
def simulate_islet_max_counts(waves: list[list[int]], K: int, rng: np.random.Generator, L: int) -> np.ndarray:
    """Return B draw-wise maximum integer weights (units of 1/L)."""
    counts = np.zeros((B_DRAWS, K), dtype=np.int64)
    draws = np.arange(B_DRAWS)
    for origins in waves:
        m = len(origins)
        if m > K:
            raise ValueError(f"wave has {m} origins but only {K} active sites")
        weight = L // m
        if m == K:
            counts += weight
            continue
        u = rng.random((B_DRAWS, K))
        idx = np.argpartition(u, m - 1, axis=1)[:, :m]
        for j in range(m):
            counts[draws, idx[:, j]] += weight
    return counts.max(axis=1)


def summarize(table: pd.DataFrame) -> dict:
    """Summary statistics of an equal-occupancy-null table (for the QC JSON)."""
    obs = table["observed_pdom"].to_numpy(float) * 100.0
    null = table["null_mean"].to_numpy(float) * 100.0
    pvals = table["p_one_sided"].to_numpy(float)
    diff = obs - null
    n = len(table)
    tt = stats.ttest_rel(obs, null)
    wx = stats.wilcoxon(obs, null, method="exact")
    wa = stats.wilcoxon(obs, null, method="approx")
    n_gt = int((obs > null).sum())
    sign = stats.binomtest(n_gt, n, 0.5, alternative="two-sided")
    se = float(diff.std(ddof=1) / np.sqrt(n))
    tcrit = float(stats.t.ppf(0.975, n - 1))
    out = {
        "n_islets": int(n),
        "null_mean_percent": float(null.mean()),
        "null_median_percent": float(np.median(null)),
        "observed_mean_percent": float(obs.mean()),
        "observed_median_percent": float(np.median(obs)),
        "mean_paired_difference_pp": float(diff.mean()),
        "median_paired_difference_pp": float(np.median(diff)),
        "mean_difference_95ci_low_pp": float(diff.mean() - tcrit * se),
        "mean_difference_95ci_high_pp": float(diff.mean() + tcrit * se),
        "cohen_dz": float(diff.mean() / diff.std(ddof=1)),
        "paired_t": float(tt.statistic),
        "paired_df": int(tt.df),
        "paired_t_p": float(tt.pvalue),
        "wilcoxon_exact_statistic": float(wx.statistic),
        "wilcoxon_exact_p": float(wx.pvalue),
        "wilcoxon_approx_p": float(wa.pvalue),
        "sign_test_statistic": n_gt,
        "sign_test_p": float(sign.pvalue),
        "n_observed_gt_null": n_gt,
        "n_observed_lt_null": int((obs < null).sum()),
        "exceptions": [
            f"{table.iloc[i]['batch']} {table.iloc[i]['instance']}"
            for i in np.where(obs < null)[0]
        ],
        "n_islets_mc_p_lt_0_05": int((pvals < 0.05).sum()),
        "n_islets_mc_p_lt_0_01": int((pvals < 0.01).sum()),
        "boxwhisker_null_median_percent": float(((table["null_mean"] * 100.0).round(2)).median()),
        "boxwhisker_observed_median_percent": float(((table["observed_pdom"] * 100.0).round(2)).median()),
        "m1_i3_null_mean_percent": float(
            table.loc[(table["batch"] == "Batch 1") & (table["instance"] == "M1-I3"), "null_mean"].iloc[0] * 100.0
        ),
        "m1_i3_p_one_sided": float(
            table.loc[(table["batch"] == "Batch 1") & (table["instance"] == "M1-I3"), "p_one_sided"].iloc[0]
        ),
        "cohorts": {},
    }
    for batch in ("Batch 1", "Batch 2"):
        sub = table.loc[table["batch"] == batch]
        o = sub["observed_pdom"].to_numpy(float) * 100.0
        nn = sub["null_mean"].to_numpy(float) * 100.0
        out["cohorts"][batch] = {
            "n_islets": int(len(sub)),
            "null_mean_percent": float(nn.mean()),
            "null_median_percent": float(np.median(nn)),
            "observed_mean_percent": float(o.mean()),
            "observed_median_percent": float(np.median(o)),
        }
    return out


def recompute_table(current: pd.DataFrame, specs: list[dict], L: int) -> pd.DataFrame:
    n_islets = len(specs)
    children = np.random.SeedSequence(SEED).spawn(n_islets)
    new = current.copy()
    for i, (spec, child) in enumerate(zip(specs, children)):
        rng = np.random.default_rng(child)
        max_counts = simulate_islet_max_counts(spec["waves"], spec["K"], rng, L)
        n = spec["n"]
        occ = max_counts / (L * n)
        null_mean = float(occ.mean())
        null_lo = float(np.quantile(occ, QUANTILE_LEVELS[0], method=QUANTILE_METHOD))
        null_hi = float(np.quantile(occ, QUANTILE_LEVELS[1], method=QUANTILE_METHOD))
        n_ge = int((max_counts >= spec["observed_count"]).sum())
        p_one = (n_ge + 1) / (B_DRAWS + 1)
        new.iloc[i, new.columns.get_loc("null_mean")] = null_mean
        new.iloc[i, new.columns.get_loc("null_lo")] = null_lo
        new.iloc[i, new.columns.get_loc("null_hi")] = null_hi
        new.iloc[i, new.columns.get_loc("delta_obs_null")] = spec["observed_pdom"] - null_mean
        new.iloc[i, new.columns.get_loc("p_one_sided")] = p_one
    return new


# ---------------------------------------------------------------------------
# Derived plotting tables
# ---------------------------------------------------------------------------
def write_derived(new: pd.DataFrame) -> dict:
    per_islet = pd.DataFrame(
        {
            "batch": new["batch"],
            "instance": new["instance"],
            "K_active_sites": new["K_active_sites"].astype(int),
            "null_mean": new["null_mean"],
            "observed_pdom": new["observed_pdom"],
            "null_percent": new["null_mean"] * 100.0,
            "observed_percent": new["observed_pdom"] * 100.0,
        }
    )
    write_csv_lf(per_islet, PER_ISLET_CSV)

    boxwhisker = pd.DataFrame(
        {
            "batch": new["batch"],
            "instance": new["instance"],
            "equal_occupancy_pct": (new["null_mean"].to_numpy(float) * 100.0).round(2),
            "observed_pct": (new["observed_pdom"].to_numpy(float) * 100.0).round(2),
        }
    )
    write_csv_lf(boxwhisker, BOXWHISKER_CSV)
    return {
        "per_islet": {
            "path": str(PER_ISLET_CSV.relative_to(FIG_ROOT)),
            "rows": int(len(per_islet)),
            "sha256": sha256_file(PER_ISLET_CSV),
        },
        "boxwhisker": {
            "path": str(BOXWHISKER_CSV.relative_to(FIG_ROOT)),
            "rows": int(len(boxwhisker)),
            "sha256": sha256_file(BOXWHISKER_CSV),
        },
    }


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main() -> int:
    print("Regenerating Figure 1E equal-occupancy null")
    print("=" * 78)
    print(f"seed={SEED} B={B_DRAWS} rng={RNG_NAME}")
    print(f"events : {EVENTS_XLSX.relative_to(PKG_ROOT)}")
    print(f"output : {NULL_CSV.relative_to(FIG_ROOT)}")

    events = pd.read_excel(EVENTS_XLSX)
    events["round_r"] = events["round_r"].astype(int)
    if not (events["round_r"].isin([0, 1]).all()):
        raise ValueError("unexpected round_r values")

    current, specs, L = build_current_and_specs(events)
    print(f"islets={len(current)} classifiable_waves={int(current['N_waves'].sum())} L={L}")

    new = recompute_table(current, specs, L)

    # Ensure observed/non-null columns are preserved exactly as recomputed.
    for col in NON_NULL_COLUMNS:
        if not new[col].astype(object).equals(current[col].astype(object)):
            raise ValueError(f"non-null column changed unexpectedly: {col}")
    null_cols = ["null_mean", "null_lo", "null_hi", "delta_obs_null", "p_one_sided"]
    for col in null_cols:
        if new[col].isna().any():
            raise ValueError(f"missing values in regenerated {col}")
    if not ((new["null_lo"] <= new["null_hi"]).all()):
        raise ValueError("null_lo > null_hi in regenerated table")
    if not ((new["p_one_sided"] > 0).all() and (new["p_one_sided"] <= 1).all()):
        raise ValueError("invalid p_one_sided values")

    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    write_csv_lf(new, NULL_CSV)
    after_bytes = NULL_CSV.read_bytes()
    after_sha = sha256_bytes(after_bytes)
    print(f"wrote {NULL_CSV.relative_to(FIG_ROOT)} ({len(new)} rows, sha256 {after_sha})")

    derived = write_derived(new)
    new_summary = summarize(new)

    qc = {
        "script": "Figure_1/code/recompute_fig1_null.py",
        "purpose": (
            "Regenerate the Figure 1E equal-occupancy null columns from the "
            "baseline wave events; observed columns are recomputed from the same events."
        ),
        "configuration": {
            "seed": SEED,
            "B": B_DRAWS,
            "rng": RNG_NAME,
            "rng_streams": RNG_STREAMS,
            "wave_order": WAVE_ORDER,
            "sampling": SAMPLING,
            "draw_algorithm": DRAW_ALGORITHM,
            "weight_scale_L": int(L),
            "quantile_method": QUANTILE_METHOD,
            "quantile_levels": QUANTILE_LEVELS,
            "null_lo_hi_definition": "2.5th and 97.5th percentiles of the B draw-wise dominant occupancies",
            "p_formula": P_FORMULA,
        },
        "seed_verification": {
            "seed_recorded_in_qc": SEED,
            "seed_appears_in_null_csv": False,
            "note": "The 40-row null CSV schema has no seed column; the seed is recorded in this QC JSON and in the generator constants.",
        },
        "inputs": {
            "baseline_wave_events": {
                "path": str(EVENTS_XLSX.relative_to(PKG_ROOT)),
                "sha256": sha256_file(EVENTS_XLSX),
                "rows": int(len(events)),
                "classifiable_rows": int((events["round_r"] == 0).sum()),
            },
        },
        "outputs": {
            "null_table": {
                "path": str(NULL_CSV.relative_to(FIG_ROOT)),
                "sha256": after_sha,
                "bytes": len(after_bytes),
                "rows": int(len(new)),
            },
            "derived": derived,
        },
        "columns_generated": COLUMNS_GENERATED,
        "observed_columns": {
            "source": "recomputed from fig1_baseline_wave_events.xlsx (round_r == 0; 1/k weighting)",
            "columns": ["N_waves", "K_active_sites", "observed_pdom", "multi_wave_fraction"],
            "N_waves_sum": int(new["N_waves"].sum()),
            "K_active_sites_sum": int(new["K_active_sites"].sum()),
        },
        "summary": new_summary,
        "notes": [
            "The null table, per-islet plotting table and box-whisker plotting table are regenerated from the same events and seed.",
            "Per-islet streams are assigned in baseline-event islet order; changing that order changes the random streams.",
            "numpy.quantile uses method='linear'; one-sided p = (#null >= observed + 1) / (B + 1).",
        ],
    }
    QC_JSON.write_text(json.dumps(qc, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print("\n=== regenerated null summary ===")
    for key in [
        "null_mean_percent",
        "null_median_percent",
        "observed_mean_percent",
        "observed_median_percent",
        "mean_paired_difference_pp",
        "mean_difference_95ci_low_pp",
        "mean_difference_95ci_high_pp",
        "cohen_dz",
        "paired_t",
        "paired_t_p",
        "wilcoxon_exact_p",
        "sign_test_p",
        "n_observed_gt_null",
        "n_islets_mc_p_lt_0_05",
        "n_islets_mc_p_lt_0_01",
        "boxwhisker_null_median_percent",
        "m1_i3_null_mean_percent",
        "m1_i3_p_one_sided",
    ]:
        print(f"  {key:38s} {new_summary[key]!r}")
    print("\nseed recorded in QC:", qc["configuration"]["seed"])
    print(f"QC JSON: {QC_JSON.relative_to(FIG_ROOT)}")
    print("done")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
