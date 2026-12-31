"""Render the Figure 1 single-panel statistical figures (Fig1C, Fig1D, Fig1E).

The plotting logic follows the original Figure 1 panel scripts; data are read
from ``Figure_1/results/tables/`` and written to:

    results/panels/Fig1C/Fig1C.pdf / .png (300 dpi) / .svg
    results/panels/Fig1D/Fig1D.pdf / .png (300 dpi) / .svg
    results/panels/Fig1E/Fig1E.pdf / .png (300 dpi) / .svg

Panel letters (C/D/E) are intentionally not embedded: the file name identifies
the panel.  The render functions assert the current table values before
plotting.

Run from the package root or from Figure_1/:
    python Figure_1/code/render_fig1_panels.py
"""
from __future__ import annotations

import hashlib
import platform
import struct
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy
from scipy.stats import ttest_rel

HERE = Path(__file__).resolve().parent
FIG_ROOT = HERE.parent  # .../Figure_1
PKG_ROOT = FIG_ROOT.parent
TABLES_DIR = FIG_ROOT / "results" / "tables"
PANELS_DIR = FIG_ROOT / "results" / "panels"

# ---------------------------------------------------------------------------
# Paths (all inputs are read-only)
# ---------------------------------------------------------------------------
WIS_CSV = TABLES_DIR / "Fig1C_representative_WIS_bar.csv"
WIS_STATS_CSV = TABLES_DIR / "Fig1C_representative_WIS_stats.csv"
WIS_SOURCE_CSV = PKG_ROOT / "manual_labels" / "derived" / "Fig1B_WIS_counts.csv"

HIST_CSV = TABLES_DIR / "Fig1D_region_count_histogram.csv"
KSTATS_CSV = TABLES_DIR / "Fig1D_region_count_stats.csv"

PAIRED_CSV = TABLES_DIR / "Fig1E_equal_occupancy_null.csv"
BOXWHISKER_CSV = TABLES_DIR / "Fig1E_dominant_occupancy_boxwhisker_data.csv"
SUMMARY_CSV = TABLES_DIR / "Fig1D_1E_summary_stats.csv"
TESTS_CSV = TABLES_DIR / "Fig1D_1E_paired_tests.csv"

# ---------------------------------------------------------------------------
# Panel style (colours/fonts from the original Figure 1 scripts; sizes and
# layout matched to the Figure 1 panels).
# ---------------------------------------------------------------------------
TEAL = "#3F7C85"       # original scripts' teal
GREY = "#C7C7C7"       # original box-whisker null grey
TEXT = "#000000"       # black text/axes
BRACKET = "#000000"    # pure black bracket/text (was 0.15 = #262626)
LINE_GREY = "#D6D6D6"  # paired-line grey

PNG_DPI = 300

# Figure 1 panel sizes and typography:
#   1C bar   ~ 3.48 x 2.08 in ; title 12 pt, axis labels 10 pt, ticks 10 pt, bar values 8 pt
#   1D hist  ~ 3.80 x 2.79 in ; title 14 pt, axis labels 10 pt, ticks 10 pt, bar values 10 pt
#   1E boxes ~ 3.55 x 2.64 in ; title 14 pt, axis labels 10 pt, ticks 10 pt, annotations 10 pt
# 1C and 1D canvases match the final panel bounding boxes; the 1E canvas is
# trimmed by 0.06 in relative to the final PDF text box (which includes font
# line-gap whitespace).  With the title gaps set below, all three axes keep the
# same physical height/scale as the final Figure 1 panels.
FIGSIZE_1C = (3.48, 2.08)
FIGSIZE_1D = (3.80, 2.79)
FIGSIZE_1E = (3.55, 2.58)

BASE_RC = {
    "font.family": "Arial",
    "font.size": 10,
    "axes.labelsize": 10,
    "axes.titlesize": 14,
    "xtick.labelsize": 10,
    "ytick.labelsize": 10,
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.major.size": 2.5,
    "ytick.major.size": 2.5,
    "axes.edgecolor": TEXT,
    "axes.labelcolor": TEXT,
    "xtick.color": TEXT,
    "ytick.color": TEXT,
    "text.color": TEXT,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "savefig.facecolor": "white",
}


# ---------------------------------------------------------------------------
# Small utilities
# ---------------------------------------------------------------------------
def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def png_size(path: Path) -> tuple[int, int]:
    """Read PNG pixel dimensions from the IHDR chunk (no Pillow dependency)."""
    with open(path, "rb") as fh:
        head = fh.read(24)
    if head[:8] != b"\x89PNG\r\n\x1a\n":
        raise ValueError(f"not a PNG: {path}")
    width, height = struct.unpack(">II", head[16:24])
    return int(width), int(height)


def save_panel(fig, stem: str, panel_meta: dict) -> dict:
    """Save PNG (300 dpi), PDF and SVG into results/panels/<PanelID>/."""
    out_dir = PANELS_DIR / stem
    out_dir.mkdir(parents=True, exist_ok=True)
    out = {}
    for ext in ("pdf", "png", "svg"):
        path = out_dir / f"{stem}.{ext}"
        kwargs = {"facecolor": "white"}
        if ext == "png":
            kwargs["dpi"] = PNG_DPI
        fig.savefig(path, **kwargs)
        out[ext] = {
            "path": path.name,
            "bytes": path.stat().st_size,
            "sha256": sha256_file(path),
        }
    plt.close(fig)
    png_w, png_h = png_size(out_dir / f"{stem}.png")
    out["png"]["width_px"] = png_w
    out["png"]["height_px"] = png_h
    out["png"]["dpi"] = PNG_DPI
    out["figsize_in"] = panel_meta["figsize_in"]
    return out


# ---------------------------------------------------------------------------
# Values: load final tables and verify them before plotting
# ---------------------------------------------------------------------------
def load_wis_bar() -> dict:
    """Fig1C representative WIS bar: weighted counts 50, 14.5, 12.5, 13, 18, 4 / 112."""
    wis = pd.read_csv(WIS_CSV)
    rows = wis[wis["is_total"].astype(str).str.lower() != "true"].copy()
    rows = rows.sort_values("region").reset_index(drop=True)
    counts = rows["weighted_wave_count"].to_numpy(float)
    total = float(counts.sum())
    fractions = counts / total * 100.0

    # Current-value assertions (fail loudly if the input tables drift).
    assert rows["region"].astype(int).tolist() == [1, 2, 3, 4, 5, 6], rows["region"].tolist()
    assert np.allclose(counts, [50.0, 14.5, 12.5, 13.0, 18.0, 4.0], atol=1e-9), counts
    assert abs(total - 112.0) < 1e-9, total
    assert np.allclose(fractions, [44.642857, 12.946429, 11.160714, 11.607143, 16.071429, 3.571429], atol=1e-4)
    label_values = [f"{v:.1f}" for v in fractions]
    assert label_values == ["44.6", "12.9", "11.2", "11.6", "16.1", "3.6"], label_values
    assert np.allclose(
        wis.loc[wis["is_total"].astype(str).str.lower() == "true", "weighted_wave_count"].to_numpy(float),
        [112.0],
    )

    # Cross-check: canonical source count table (old script input) and stats table.
    src = pd.read_csv(WIS_SOURCE_CSV)
    src_rows = src[src["wis"].astype(str).str.strip().str.lower() != "total"].copy()
    assert np.allclose(src_rows["count"].to_numpy(float), counts, atol=1e-9), src_rows
    stats = pd.read_csv(WIS_STATS_CSV).set_index("metric")["value"]
    assert int(float(stats["n_waves_annotated"])) == 112
    assert abs(float(stats["dominant_occupancy_percent"]) - 44.6429) < 1e-3
    assert abs(float(stats["total_weighted_waves"]) - 112.0) < 1e-9

    return {
        "regions": rows["region"].astype(int).tolist(),
        "labels": [str(int(r)) for r in rows["region"]],
        "counts": counts.tolist(),
        "total": total,
        "fractions_percent": fractions.tolist(),
        "value_labels": label_values,
        "n_waves_annotated": int(float(stats["n_waves_annotated"])),
        "dominant_region": int(float(stats["dominant_region"])),
        "dominant_occupancy_percent": float(stats["dominant_occupancy_percent"]),
        "multi_origin_wave_percent": float(stats["multi_origin_wave_percent"]),
        "source_recording": str(stats["source_recording"]),
    }


def load_k_histogram() -> dict:
    """Fig1D K distribution: K = 2..7 -> 1, 11, 8, 10, 7, 3 islets (n = 40)."""
    hist = pd.read_csv(HIST_CSV).sort_values("K_active_sites").reset_index(drop=True)
    paired = pd.read_csv(PAIRED_CSV)
    k = hist["K_active_sites"].to_numpy(int)
    n = hist["n_islets"].to_numpy(int)

    # Recompute from the canonical 40-islet input and compare with the plot table.
    recomputed = paired["K_active_sites"].value_counts().sort_index()
    assert np.array_equal(k, recomputed.index.to_numpy(int)), (k, recomputed.index.tolist())
    assert np.array_equal(n, recomputed.to_numpy(int)), (n, recomputed.tolist())

    # Current-value assertions.
    assert k.tolist() == [2, 3, 4, 5, 6, 7], k.tolist()
    assert n.tolist() == [1, 11, 8, 10, 7, 3], n.tolist()
    assert n.sum() == 40 and len(paired) == 40

    # Cross-check the curated stats table.
    kstats = pd.read_csv(KSTATS_CSV).sort_values("K_active_sites").reset_index(drop=True)
    assert kstats["K_active_sites"].astype(int).tolist() == k.tolist()
    assert kstats["n_islets"].astype(int).tolist() == n.tolist()
    assert np.allclose(kstats["percent_of_islets"].to_numpy(float), n / n.sum() * 100.0)

    return {
        "k_active_sites": k.tolist(),
        "n_islets": n.tolist(),
        "n_islets_total": int(n.sum()),
        "mean_k": float(np.average(k, weights=n)),
        "value_labels": [str(int(v)) for v in n],
    }


def load_paired_occupancy() -> dict:
    """Fig1E per-islet observed vs equal-occupancy null dominant occupancy."""
    df = pd.read_csv(PAIRED_CSV)
    assert len(df) == 40, len(df)
    null_pct = (df["null_mean"] * 100.0).to_numpy(float)
    obs_pct = (df["observed_pdom"] * 100.0).to_numpy(float)
    data = pd.DataFrame(
        {
            "batch": df["batch"],
            "instance": df["instance"],
            "equal_occupancy_pct": null_pct.round(2),
            "observed_pct": obs_pct.round(2),
        }
    )

    # Current-value assertions.
    med_null = float(np.median(null_pct))
    med_obs = float(np.median(obs_pct))
    mean_null = float(null_pct.mean())
    mean_obs = float(obs_pct.mean())
    assert abs(med_null - 30.5342) < 1e-3, med_null
    assert abs(med_obs - 50.0) < 1e-9, med_obs
    assert abs(mean_null - 33.0403) < 1e-3, mean_null
    assert abs(mean_obs - 53.1003) < 1e-3, mean_obs
    assert int((obs_pct > null_pct).sum()) == 39
    assert f"{med_null:.1f}%" == "30.5%"
    assert f"{med_obs:.1f}%" == "50.0%"

    # Two-sided paired t-test (same call as the canonical box-whisker script).
    ttest = ttest_rel(null_pct, obs_pct)
    p_value = float(ttest.pvalue)
    t_stat = float(abs(ttest.statistic))
    df_test = int(len(df) - 1)
    assert abs(p_value - 2.5522294791157252e-12) < 1e-16, p_value
    assert abs(t_stat - 10.00092771344945) < 1e-9, t_stat
    assert p_value < 0.001

    # Cross-check against the curated statistics tables and rounded plot table.
    summary = pd.read_csv(SUMMARY_CSV).set_index("metric")["value"]
    assert abs(float(summary["p_value_paired_t"]) - p_value) < 1e-16
    assert abs(float(summary["observed_dominant_occupancy_median_percent"]) - med_obs) < 1e-9
    assert abs(float(summary["null_dominant_occupancy_median_percent"]) - med_null) < 1e-3
    assert abs(float(summary["observed_dominant_occupancy_mean_percent"]) - mean_obs) < 1e-3
    assert abs(float(summary["null_dominant_occupancy_mean_percent"]) - mean_null) < 1e-3
    tests = pd.read_csv(TESTS_CSV)
    primary = tests[tests["test"].str.startswith("Paired t-test")].iloc[0]
    assert int(primary["n_islets"]) == 40
    assert abs(float(primary["statistic"]) - t_stat) < 1e-9
    assert int(primary["df"]) == df_test
    assert abs(float(primary["p_value"]) - p_value) < 1e-16

    box = pd.read_csv(BOXWHISKER_CSV)
    assert len(box) == 40
    merged = data.merge(
        box,
        on=["batch", "instance"],
        suffixes=("_full", "_box"),
        validate="one_to_one",
    )
    assert len(merged) == 40
    assert np.allclose(merged["equal_occupancy_pct_full"], merged["equal_occupancy_pct_box"], atol=0.006)
    assert np.allclose(merged["observed_pct_full"], merged["observed_pct_box"], atol=0.006)

    return {
        "data": data,
        "null_pct": null_pct,
        "obs_pct": obs_pct,
        "n_islets": int(len(df)),
        "median_null": med_null,
        "median_obs": med_obs,
        "mean_null": mean_null,
        "mean_obs": mean_obs,
        "q1_null": float(np.quantile(null_pct, 0.25)),
        "q3_null": float(np.quantile(null_pct, 0.75)),
        "q1_obs": float(np.quantile(obs_pct, 0.25)),
        "q3_obs": float(np.quantile(obs_pct, 0.75)),
        "min_null": float(null_pct.min()),
        "max_null": float(null_pct.max()),
        "min_obs": float(obs_pct.min()),
        "max_obs": float(obs_pct.max()),
        "n_obs_gt_null": int((obs_pct > null_pct).sum()),
        "t_stat": t_stat,
        "df": df_test,
        "p_value": p_value,
        "median_annotations": [f"{med_null:.1f}%", f"{med_obs:.1f}%"],
    }


# ---------------------------------------------------------------------------
# Fig1C - representative initiation-region occupancy bar
# ---------------------------------------------------------------------------
def render_fig1c(vals: dict) -> dict:
    x = np.arange(len(vals["counts"]))
    with plt.rc_context(BASE_RC):
        fig, ax = plt.subplots(figsize=FIGSIZE_1C)
        ax.bar(x, vals["fractions_percent"], width=0.68, color=TEAL, edgecolor="none", zorder=2)
        for xi, yi, lab in zip(x, vals["fractions_percent"], vals["value_labels"]):
            # va="baseline"; the ~2.2-unit gap (4.2 pt) matches the final panel.
            ax.text(xi, yi + 2.2, f"{lab}%", ha="center", va="baseline", fontsize=8)
        ax.set_xticks(x)
        ax.set_xticklabels(vals["labels"])
        ax.set_xlabel("wave-initiation regions")
        ax.set_ylabel("Waves (%)")
        # Title gap matched to the final panel (ink-to-axes gap ~22 pt).
        ax.set_title("Initiation-region occupancy", fontsize=12, pad=13.3)
        ax.set_ylim(0, 50)
        ax.set_yticks([0, 20, 40])
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.tick_params(direction="out", pad=2)
        fig.tight_layout(pad=0.2)
        meta = {
            "figsize_in": list(FIGSIZE_1C),
            "title": "Initiation-region occupancy",
            "xlabel": "wave-initiation regions",
            "ylabel": "Waves (%)",
            "value_labels": [f"{lab}%" for lab in vals["value_labels"]],
            "annotation_style": "one-decimal percent labels above bars; y ticks 0/20/40",
        }
        files = save_panel(fig, "Fig1C", meta)

    return {
        "files": files,
        "values": {
            "regions": vals["regions"],
            "weighted_wave_counts": vals["counts"],
            "total_weighted_waves": vals["total"],
            "fractions_percent": [round(v, 4) for v in vals["fractions_percent"]],
            "value_labels": [f"{lab}%" for lab in vals["value_labels"]],
            "n_waves_annotated": vals["n_waves_annotated"],
            "dominant_region": vals["dominant_region"],
            "dominant_occupancy_percent": vals["dominant_occupancy_percent"],
            "multi_origin_wave_percent": vals["multi_origin_wave_percent"],
            "source_recording": vals["source_recording"],
        },
        "meta": meta,
    }


# ---------------------------------------------------------------------------
# Fig1D - number of recurrent initiation regions per islet
# ---------------------------------------------------------------------------
def render_fig1d(vals: dict) -> dict:
    k = np.asarray(vals["k_active_sites"], dtype=float)
    n = np.asarray(vals["n_islets"], dtype=float)
    with plt.rc_context(BASE_RC):
        fig, ax = plt.subplots(figsize=FIGSIZE_1D)
        ax.bar(k, n, width=0.68, color=TEAL, edgecolor="none", zorder=2)
        for xi, yi, lab in zip(k, n, vals["value_labels"]):
            # va="baseline"; the ~0.42-unit gap (4.5 pt) matches the final panel.
            ax.text(xi, yi + 0.42, lab, ha="center", va="baseline", fontsize=10)
        ax.set_xlabel("Recurrent initiation regions per islet")
        ax.set_ylabel("Number of islets")
        # Title gap matched to the final panel (ink-to-axes gap ~30 pt).
        ax.set_title("Number of recurrent initiation regions", fontsize=14, pad=20.0)
        ax.set_xticks(k)
        ax.set_xticklabels([str(int(v)) for v in k])
        ax.set_ylim(0, 13)
        ax.set_yticks([0, 4, 8, 12])
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.tick_params(direction="out", pad=2)
        fig.tight_layout(pad=0.2)
        meta = {
            "figsize_in": list(FIGSIZE_1D),
            "title": "Number of recurrent initiation regions",
            "xlabel": "Recurrent initiation regions per islet",
            "ylabel": "Number of islets",
            "value_labels": vals["value_labels"],
            "annotation_style": "integer islet counts above bars; y ticks 0/4/8/12",
        }
        files = save_panel(fig, "Fig1D", meta)

    return {
        "files": files,
        "values": {
            "k_active_sites": vals["k_active_sites"],
            "n_islets": vals["n_islets"],
            "n_islets_total": vals["n_islets_total"],
            "mean_k_active_sites": round(vals["mean_k"], 4),
            "distribution": "2:1; 3:11; 4:8; 5:10; 6:7; 7:3",
            "value_labels": vals["value_labels"],
        },
        "meta": meta,
    }


# ---------------------------------------------------------------------------
# Fig1E - paired box-whisker of dominant-region occupancy
# ---------------------------------------------------------------------------
def render_fig1e(vals: dict) -> dict:
    null_pct = vals["null_pct"]
    obs_pct = vals["obs_pct"]
    groups = [("Equal occupancy", GREY, null_pct), ("Observed", TEAL, obs_pct)]
    positions = np.arange(len(groups))

    def bracket(ax, x1, x2, y, h, text, fs=10, text_gap=4.3):
        ax.plot([x1, x1, x2, x2], [y, y + h, y + h, y], color=BRACKET, lw=1.0, clip_on=False)
        ax.text((x1 + x2) / 2.0, y + h + text_gap, text, ha="center", va="baseline",
                fontsize=fs, color=BRACKET)

    with plt.rc_context(BASE_RC):
        fig, ax = plt.subplots(figsize=FIGSIZE_1E)
        for i, (lab, col, v) in enumerate(groups):
            ax.boxplot(
                [v],
                positions=[i],
                widths=0.5,
                whis=(0, 100),
                showfliers=False,
                patch_artist=True,
                zorder=2,
                boxprops=dict(facecolor=col, edgecolor=col, alpha=0.35, linewidth=1.6),
                medianprops=dict(color=col, linewidth=2.4),
                whiskerprops=dict(color=col, linewidth=1.4),
                capprops=dict(color=col, linewidth=1.4),
            )

        # Same-islet paired lines (drawn from the rounded values, as in the canonical script).
        for row in vals["data"][["equal_occupancy_pct", "observed_pct"]].to_numpy(float):
            ax.plot(positions, row, color="0.45", lw=0.8, alpha=0.30, zorder=1)

        # Individual islets, fixed jitter as in the canonical script (seed 7).
        rng = np.random.default_rng(7)
        for i, (lab, col, v) in enumerate(groups):
            x = i + rng.uniform(-0.05, 0.05, size=len(v))
            ax.scatter(x, v, s=16, facecolor="white", edgecolor=col, linewidth=1.0, zorder=3)

        # Median annotations (30.5% and 50.0%).
        ax.text(0, 77.8, vals["median_annotations"][0], ha="center", va="baseline",
                fontsize=10, color=TEXT)
        ax.text(1, 92.6, vals["median_annotations"][1], ha="center", va="baseline",
                fontsize=10, color=TEXT)

        # Bracket: the panel displays P < 0.001; exact P is computed from the
        # current data and recorded in the README/report.
        bracket(ax, 0.0, 1.0, 103.7, 3.2, "p < 0.001")

        ax.set_xticks(positions)
        ax.set_xticklabels([g[0] for g in groups], fontsize=10)
        ax.set_ylabel("Dominant-region occupancy (%)")
        # Title gap matched to the final panel (ink-to-axes gap ~32 pt).
        ax.set_title("Dominant-region occupancy", fontsize=14, pad=21.8)
        ax.set_ylim(-3, 118)
        ax.set_yticks([0, 50, 100])
        ax.set_xlim(-0.6, len(groups) - 0.4)
        for s in ["top", "right"]:
            ax.spines[s].set_visible(False)
        ax.tick_params(labelsize=10, direction="out", pad=2)
        fig.tight_layout(pad=0.2)
        meta = {
            "figsize_in": list(FIGSIZE_1E),
            "title": "Dominant-region occupancy",
            "xlabel": None,
            "ylabel": "Dominant-region occupancy (%)",
            "median_annotations": vals["median_annotations"],
            "bracket": "p < 0.001",
            "exact_p_value": vals["p_value"],
            "exact_t": vals["t_stat"],
            "df": vals["df"],
            "annotation_style": (
                "group medians 30.5% / 50.0% annotated above the whiskers; "
                "bracket p < 0.001 (exact two-sided paired t P = 2.552e-12 documented)"
            ),
        }
        files = save_panel(fig, "Fig1E", meta)

    return {
        "files": files,
        "values": {
            "n_islets": vals["n_islets"],
            "equal_occupancy": {
                "median_percent": round(vals["median_null"], 4),
                "mean_percent": round(vals["mean_null"], 4),
                "q1_percent": round(vals["q1_null"], 4),
                "q3_percent": round(vals["q3_null"], 4),
                "min_percent": round(vals["min_null"], 4),
                "max_percent": round(vals["max_null"], 4),
            },
            "observed": {
                "median_percent": round(vals["median_obs"], 4),
                "mean_percent": round(vals["mean_obs"], 4),
                "q1_percent": round(vals["q1_obs"], 4),
                "q3_percent": round(vals["q3_obs"], 4),
                "min_percent": round(vals["min_obs"], 4),
                "max_percent": round(vals["max_obs"], 4),
            },
            "median_annotations": vals["median_annotations"],
            "bracket_annotation": "p < 0.001",
            "n_islets_observed_gt_null": vals["n_obs_gt_null"],
            "paired_t": round(vals["t_stat"], 6),
            "df": vals["df"],
            "p_value": vals["p_value"],
            "p_value_scientific": f"{vals['p_value']:.6e}",
            "box_statistics": "median / IQR (matplotlib linear quartiles); whiskers = full range",
        },
        "meta": meta,
    }


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main() -> int:
    print("=" * 78)
    print("Figure 1 single-panel render (1C, 1D, 1E)")
    print(f"Figure_1 root : {FIG_ROOT}")
    print(f"Output root   : {PANELS_DIR}")
    print(f"Python {platform.python_version()} | matplotlib {matplotlib.__version__} | "
          f"numpy {np.__version__} | pandas {pd.__version__} | scipy {scipy.__version__}")
    print("=" * 78)

    wis = load_wis_bar()
    hist = load_k_histogram()
    paired = load_paired_occupancy()

    print("\n[Fig1C] representative initiation-region occupancy (demo recording)")
    print("  counts:", dict(zip(wis["labels"], wis["counts"])), "| total:", wis["total"])
    print("  fractions (%):", [round(v, 2) for v in wis["fractions_percent"]])
    print("  value labels:", [f"{v}%" for v in wis["value_labels"]])
    print("  n waves annotated:", wis["n_waves_annotated"],
          "| dominant region:", wis["dominant_region"],
          "| dominant occupancy:", f"{wis['dominant_occupancy_percent']:.2f}%")

    print("\n[Fig1D] recurrent initiation regions per islet (40-islet baseline cohort)")
    print("  K counts:", dict(zip(hist["k_active_sites"], hist["n_islets"])),
          "| n islets:", hist["n_islets_total"], "| mean K:", round(hist["mean_k"], 2))

    print("\n[Fig1E] dominant-region occupancy, observed vs equal-occupancy null")
    print(f"  n islets: {paired['n_islets']}")
    print(f"  medians: equal occupancy {paired['median_null']:.2f}%  |  observed {paired['median_obs']:.2f}%")
    print(f"  means  : equal occupancy {paired['mean_null']:.2f}%  |  observed {paired['mean_obs']:.2f}%")
    print(f"  annotations: {paired['median_annotations'][0]} / {paired['median_annotations'][1]} ; "
          "bracket p < 0.001")
    print(f"  two-sided paired t-test: t = {paired['t_stat']:.4f}, df = {paired['df']}, "
          f"P = {paired['p_value']:.6e}")
    print(f"  observed > null: {paired['n_obs_gt_null']}/{paired['n_islets']} islets")

    results = {
        "Fig1C": render_fig1c(wis),
        "Fig1D": render_fig1d(hist),
        "Fig1E": render_fig1e(paired),
    }

    print("\nFiles written:")
    for panel, res in results.items():
        for ext in ("pdf", "png", "svg"):
            f = res["files"][ext]
            extra = ""
            if ext == "png":
                extra = f" ({f['width_px']}x{f['height_px']} px @ {f['dpi']} dpi)"
            print(f"  {panel}/{f['path']:14s} {f['bytes']:>8d} bytes{extra}  sha256={f['sha256'][:16]}...")
    print("Done.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
