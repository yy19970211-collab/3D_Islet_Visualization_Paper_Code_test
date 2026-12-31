"""Render the Figure S7 statistical panels (S7A per-islet WIS grid; S7B K-score).

Reads the flat tables in ``Sfigure_7/results/tables/`` (and the 3C target table
for the S7A cross-check) and writes:

    results/panels/FigS7A/FigS7A.pdf / .png (300 dpi) / .svg  18 per-islet WIS panels (4x5 grid)
    results/panels/FigS7B/FigS7B.pdf / .png (300 dpi) / .svg  K-score (k = 5) paired box-whisker

Panel letters (A/B) are not embedded.  Annotations are computed from the inputs
and asserted against the result tables.  The k-sweep statistics remain in
``S7B_knn_statistics.csv``; the optional k-sweep companion render is not part of
this statistical package.  The plotting logic and styling are unchanged from the
reference renderer; only paths and output locations were adapted.

Run from anywhere:
    python Figure_3/Sfigure_7/code/render_figs7_panels.py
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
from matplotlib.offsetbox import AnchoredOffsetbox, HPacker, TextArea
from matplotlib.patches import Patch
from scipy.stats import ttest_rel

FIG_ROOT = Path(__file__).resolve().parents[2]  # .../Figure_3
S7 = FIG_ROOT / "Sfigure_7"
PANELS = S7 / "results" / "panels"
S7_PLOT = S7 / "results" / "tables"
S7_STATS = S7_PLOT

A_PANELS_CSV = S7_PLOT / "S7A_WIS_complete_panels.csv"
A_MAP_CSV = S7_PLOT / "S7A_panel_to_islet.csv"
C_ISLETS_CSV = FIG_ROOT / "results" / "tables" / "3C_targeted_site_per_islet.csv"

B_K5_CSV = S7_PLOT / "S7B_knn_islet_scores_k5.csv"
B_ALLK_CSV = S7_PLOT / "S7B_knn_islet_scores_all_k.csv"
B_STATS_CSV = S7_STATS / "S7B_knn_statistics.csv"
B_MOUSE_CSV = S7_STATS / "S7B_knn_mouse_level_summary.csv"
B_MANUAL_CSV = S7_STATS / "S7B_manual_primary_paired_test.csv"
B_CORR_CSV = S7_STATS / "S7B_manual_vs_auto_correlations.csv"
QC_SLOW_CSV = S7_STATS / "S7_QC_slow_oscillation_summary.csv"

# ---------------------------------------------------------------------------
# Panel style: colours and fonts follow the reference S7 panels.
# ---------------------------------------------------------------------------
BLUE = "#4556E5"          # before ablation (final bar colour, S7A)
RED = "#B24348"           # after ablation (final bar colour, S7A)
TARGET_RED = "#FF0000"    # target-site x tick labels (final S7A)
PRE_GREY = "#8E8E8E"      # K-score pre (archived script + final S7B)
POST_TEAL = "#3F7C85"     # K-score post (archived script + final S7B)
BRACKET = "#222222"
TEXT = "#000000"

PNG_DPI = 300

# S7A geometry (inches), measured from the final 4x5 grid (axes 2.38 x 1.84 in,
# column step 2.88 in, row step 2.40 in).  The final figure places S7B in the two
# empty slots of row 4; this standalone S7A leaves them empty.
FIGSIZE_S7A = (15.00, 11.00)
A_LEFT0 = 0.91
A_TOP0 = 1.10
A_AX_W = 2.38
A_AX_H = 1.84
A_COL_STEP = 2.88
A_ROW_STEP = 2.40
A_NROWS, A_NCOLS = 4, 5

# S7B geometry (inches).
FIGSIZE_S7B = (5.80, 3.95)
AX_S7B = (0.85, 0.60, 4.45, 2.75)

RC_COMMON = {
    "font.family": "Arial",
    "axes.edgecolor": TEXT,
    "axes.labelcolor": TEXT,
    "xtick.color": TEXT,
    "ytick.color": TEXT,
    "text.color": TEXT,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "savefig.facecolor": "white",
}

RC_S7A = {
    **RC_COMMON,
    "font.size": 9.5,
    "axes.labelsize": 9.5,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "axes.linewidth": 0.8,
    "xtick.major.width": 0.7,
    "ytick.major.width": 0.7,
    "xtick.major.size": 3.5,
    "ytick.major.size": 3.5,
    "xtick.direction": "out",
    "ytick.direction": "out",
}

RC_S7B = {
    **RC_COMMON,
    "font.size": 10.5,
    "axes.labelsize": 11.5,
    "xtick.labelsize": 11,
    "ytick.labelsize": 10.5,
    "axes.linewidth": 0.8,
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
    "xtick.major.size": 3.0,
    "ytick.major.size": 3.0,
    "xtick.direction": "out",
    "ytick.direction": "out",
}

S7A_TITLE_SEGMENTS = [
    ("Wave-Initiation Distribution per Islet, ", TEXT),
    ("before", BLUE),
    (" vs ", TEXT),
    ("after", RED),
    (" ablation", TEXT),
]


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


def pdf_page_count(path: Path) -> int:
    """Count PDF pages via pypdf if available (optional QA check)."""
    try:
        from pypdf import PdfReader
    except ImportError:  # pragma: no cover - depends on the local environment
        return -1
    return len(PdfReader(str(path)).pages)


def save_panel(fig, stem: str, panel_meta: dict) -> dict:
    """Save PNG (300 dpi), PDF and SVG to ``results/panels/<stem>/``; return file metadata."""
    outdir = PANELS / stem
    outdir.mkdir(parents=True, exist_ok=True)
    out = {}
    for ext in ("pdf", "png", "svg"):
        path = outdir / f"{stem}.{ext}"
        kwargs = {"facecolor": "white"}
        if ext == "png":
            kwargs["dpi"] = PNG_DPI
        fig.savefig(path, **kwargs)
        out[ext] = {
            "path": f"{stem}/{path.name}",
            "bytes": path.stat().st_size,
            "sha256": sha256_file(path),
        }
    plt.close(fig)
    png_w, png_h = png_size(outdir / f"{stem}.png")
    out["png"]["width_px"] = png_w
    out["png"]["height_px"] = png_h
    out["png"]["dpi"] = PNG_DPI
    with open(outdir / f"{stem}.pdf", "rb") as fh:
        assert fh.read(5) == b"%PDF-", f"bad PDF header: {stem}"
    assert "<svg" in (outdir / f"{stem}.svg").read_text(encoding="utf-8")[:400], f"bad SVG header: {stem}"
    out["pdf"]["pages"] = pdf_page_count(outdir / f"{stem}.pdf")
    out["figsize_in"] = panel_meta["figsize_in"]
    return out


def add_bracket(ax, x1: float, x2: float, y: float, h: float, text: str,
                text_y: float, fontsize: float = 12, color: str = BRACKET) -> None:
    """Significance bracket (horizontal line with short downward legs) + p label."""
    ax.plot([x1, x1, x2, x2], [y, y + h, y + h, y], color=color, lw=1.0,
            clip_on=False, solid_capstyle="butt", zorder=6)
    ax.text((x1 + x2) / 2.0, text_y, text, ha="center", va="bottom",
            fontsize=fontsize, color="#222222", clip_on=False, zorder=6)


def add_multicolor_title(fig, segments, fontsize, x=0.5, y=0.97):
    """Centred multi-colour figure title built from HPacker/TextArea (vector text)."""
    areas = [TextArea(s, textprops=dict(color=c, fontsize=fontsize, family="Arial"))
             for s, c in segments]
    box = HPacker(children=areas, align="baseline", pad=0, sep=0)
    anchored = AnchoredOffsetbox(loc="upper center", child=box, pad=0, frameon=False,
                                 bbox_to_anchor=(x, y), bbox_transform=fig.transFigure,
                                 borderpad=0)
    fig.add_artist(anchored)


# ---------------------------------------------------------------------------
# Values: load final tables and verify them before plotting
# ---------------------------------------------------------------------------
def load_s7a() -> dict:
    """S7A per-islet WIS occupancy panels (18 islets, common 0-100% scale)."""
    panels = pd.read_csv(A_PANELS_CSV)
    mapping = pd.read_csv(A_MAP_CSV)
    c3 = pd.read_csv(C_ISLETS_CSV).set_index("islet")

    assert len(mapping) == 18 and mapping["panel"].astype(int).tolist() == list(range(1, 19))
    assert mapping["islet"].nunique() == 18
    assert len(panels) == 93, len(panels)
    assert panels["panel"].nunique() == 18
    # Cohort order (final): panel 1 = Islet_1_1, panel 18 = Islet_12_2.
    assert mapping["islet"].iloc[0] == "Islet_1_1" and mapping["islet"].iloc[-1] == "Islet_12_2"
    assert mapping["islet"].tolist() == list(c3.index), "S7A mapping is not in 3C cohort order"
    # Each islet's before and after fractions sum to 100%.
    sums = panels.groupby("islet")[["before_fraction", "after_fraction"]].sum()
    assert np.allclose(sums["before_fraction"].to_numpy(float), 1.0, atol=1e-12), sums
    assert np.allclose(sums["after_fraction"].to_numpy(float), 1.0, atol=1e-12), sums
    # Target-site fractions reproduce the 3C per-islet target fractions exactly.
    target = panels[panels["is_target"].astype(str).str.lower() == "true"]
    tg = target.groupby("islet")[["before_fraction", "after_fraction"]].sum()
    assert np.allclose(tg["before_fraction"].reindex(c3.index).to_numpy(float),
                       c3["target_before"].to_numpy(float), atol=1e-12)
    assert np.allclose(tg["after_fraction"].reindex(c3.index).to_numpy(float),
                       c3["target_after"].to_numpy(float), atol=1e-12)
    # Target flags agree with the mapping's target_sites.
    panel_meta = []
    for _, row in mapping.iterrows():
        p = int(row["panel"])
        islet = row["islet"]
        d = panels[panels["panel"] == p].sort_values("site")
        assert d["islet"].nunique() == 1 and d["islet"].iloc[0] == islet
        target_sites = sorted(int(s) for s in d.loc[
            d["is_target"].astype(str).str.lower() == "true", "site"])
        assert target_sites == sorted(int(x) for x in str(row["target_sites"]).split("+"))
        assert d["site"].astype(int).tolist() == list(range(1, int(d["site"].max()) + 1))
        panel_meta.append({
            "panel": p,
            "islet": islet,
            "target_sites": "+".join(str(s) for s in target_sites),
            "n_before": int(row["n_before"]),
            "n_after": int(row["n_after"]),
            "n_sites": int(len(d)),
            "observed_sites": str(row["observed_sites"]),
            "newly_emerged_sites": "" if pd.isna(row["newly_emerged_sites"]) else str(row["newly_emerged_sites"]),
        })
    max_sum_dev = float(max(
        np.abs(sums["before_fraction"].to_numpy(float) - 1.0).max(),
        np.abs(sums["after_fraction"].to_numpy(float) - 1.0).max(),
    ))
    max_target_dev = float(max(
        np.abs(tg["before_fraction"].reindex(c3.index).to_numpy(float)
               - c3["target_before"].to_numpy(float)).max(),
        np.abs(tg["after_fraction"].reindex(c3.index).to_numpy(float)
               - c3["target_after"].to_numpy(float)).max(),
    ))
    return {
        "n_panels": 18,
        "n_islets": 18,
        "n_islet_site_rows": int(len(panels)),
        "panel_order": mapping["islet"].tolist(),
        "target_sites": {r["islet"]: r["target_sites"] for r in panel_meta},
        "panels": panel_meta,
        "wave_counts": {"n_before_total": int(mapping["n_before"].sum()),
                        "n_after_total": int(mapping["n_after"].sum())},
        "max_before_after_sum_deviation": max_sum_dev,
        "max_target_fraction_vs_3C_deviation": max_target_dev,
        "inferential_test": None,
        "scale": "common 0-100% y axis for all 18 panels, as in the final figure",
    }


def _load_s7b_common() -> dict:
    """Shared loader/validator for S7B K-score (k = 5) and the optional k-sweep."""
    k5 = pd.read_csv(B_K5_CSV)
    allk = pd.read_csv(B_ALLK_CSV)
    stats = pd.read_csv(B_STATS_CSV).sort_values("k").reset_index(drop=True)
    mouse = pd.read_csv(B_MOUSE_CSV).iloc[0]
    manual = pd.read_csv(B_MANUAL_CSV).iloc[0]
    corr = pd.read_csv(B_CORR_CSV)
    qc = pd.read_csv(QC_SLOW_CSV)
    mapping = pd.read_csv(A_MAP_CSV)

    # Cohort order as in S7A (panel 1 = Islet_1_1 ... panel 18 = Islet_12_2).
    cohort = mapping["islet"].tolist()
    assert set(k5["islet"]) == set(cohort) and len(k5) == 18, len(k5)
    k5 = k5.set_index("islet").loc[cohort].reset_index()
    assert sorted(allk["k"].astype(int).unique().tolist()) == [1, 3, 5, 10, 30]
    assert len(allk) == 90 and allk["islet"].nunique() == 18
    assert stats["k"].astype(int).tolist() == [1, 3, 5, 10, 30]
    assert stats["n"].astype(int).tolist() == [18] * 5
    # The k = 5 plot table must equal the k = 5 slice of the all-k table.
    allk5 = allk[allk["k"] == 5].set_index("islet").loc[cohort]
    assert np.allclose(k5["score_pre"].to_numpy(float), allk5["score_pre"].to_numpy(float), atol=1e-12)
    assert np.allclose(k5["score_post"].to_numpy(float), allk5["score_post"].to_numpy(float), atol=1e-12)

    pre = k5["score_pre"].to_numpy(float)
    post = k5["score_post"].to_numpy(float)
    ttest = ttest_rel(post, pre)
    t_stat = float(ttest.statistic)
    p_value = float(ttest.pvalue)
    df = 17
    n_down = int((post < pre).sum())
    n_up = int((post > pre).sum())
    assert n_down == 14 and n_up == 4, (n_down, n_up)

    row5 = stats[stats["k"] == 5].iloc[0]
    assert abs(float(row5["mean_pre"]) - pre.mean()) < 1e-12
    assert abs(float(row5["mean_post"]) - post.mean()) < 1e-12
    assert abs(float(row5["mean_change"]) - float(np.mean(post - pre))) < 1e-12
    assert abs(float(row5["p_ttest"]) - p_value) < 1e-16
    assert int(row5["down"]) == n_down
    assert abs(p_value - 0.011295997455590213) < 1e-16

    # Mouse-level sensitivity (10 mice; mouse inferred from the first islet index).
    assert int(mouse["n"]) == 10
    assert abs(float(mouse["paired_p"]) - 0.06520090720599307) < 1e-16
    assert int(mouse["n_decrease"]) == 8 and int(mouse["n_increase"]) == 2

    # Manual xlsx-based primary test (18/18 down; rounded source values).
    assert int(manual["n"]) == 18 and int(manual["n_down"]) == 18 and int(manual["n_up"]) == 0
    assert abs(float(manual["paired_p"]) - 3.2947566358897875e-07) < 1e-18

    # Manual-vs-automated agreement (modest; cohort-level direction only).
    corr_map = {str(r["comparison"]): float(r["pearson_r"]) for _, r in corr.iterrows()}
    assert abs(corr_map["manual_pre vs knn_pre"] - 0.23176212314176473) < 1e-12
    assert abs(corr_map["manual_post vs knn_post"] - 0.06146448057129338) < 1e-12
    assert abs(corr_map["manual_drop vs knn_drop"] - 0.294171779004614) < 1e-12

    # Slow-oscillation QC: records excluded from automated wave-origin data.
    qc_map = {str(r["phase"]): int(r["n_removed"]) for _, r in qc.iterrows()}
    assert qc_map == {"10G": 47, "abla": 62, "total": 109}, qc_map
    assert int(qc.loc[qc["phase"] == "total", "n_islets_affected"].iloc[0]) == 14

    # Per-k means, p-values, CIs and down counts (k-sweep companion).
    sweep = []
    for k in [1, 3, 5, 10, 30]:
        d = allk[allk["k"] == k].set_index("islet").loc[cohort]
        a = d["score_pre"].to_numpy(float)
        b = d["score_post"].to_numpy(float)
        diff = b - a
        tt = ttest_rel(b, a)
        srow = stats[stats["k"] == k].iloc[0]
        assert abs(float(srow["mean_pre"]) - a.mean()) < 1e-12
        assert abs(float(srow["mean_post"]) - b.mean()) < 1e-12
        assert abs(float(srow["mean_change"]) - diff.mean()) < 1e-12
        assert abs(float(srow["p_ttest"]) - float(tt.pvalue)) < 1e-16
        assert int(srow["down"]) == int((diff < 0).sum())
        n = len(diff)
        se = diff.std(ddof=1) / np.sqrt(n)
        tcrit = float(scipy.stats.t.ppf(0.975, n - 1))
        sweep.append({
            "k": int(k),
            "n": int(n),
            "mean_pre": round(float(a.mean()), 6),
            "mean_post": round(float(b.mean()), 6),
            "mean_change": round(float(diff.mean()), 6),
            "ci95_low": round(float(diff.mean() - tcrit * se), 6),
            "ci95_high": round(float(diff.mean() + tcrit * se), 6),
            "paired_t": round(float(tt.statistic), 6),
            "p_ttest": float(tt.pvalue),
            "p_ttest_scientific": f"{float(tt.pvalue):.6e}",
            "p_wilcoxon": float(srow["p_wilcoxon"]),
            "down": int((diff < 0).sum()),
            "up": int((diff > 0).sum()),
            "n_tie": int((diff == 0).sum()),
        })

    return {
        "k5": k5,
        "sweep": sweep,
        "k5_stats": {
            "n": 18,
            "k": 5,
            "mean_pre": round(float(pre.mean()), 6),
            "mean_post": round(float(post.mean()), 6),
            "median_pre": round(float(np.median(pre)), 6),
            "median_post": round(float(np.median(post)), 6),
            "mean_change": round(float(np.mean(post - pre)), 6),
            "paired_t": round(t_stat, 6),
            "df": df,
            "p_value": p_value,
            "p_value_scientific": f"{p_value:.6e}",
            "cohen_dz": round(float(np.mean(post - pre) / np.std(post - pre, ddof=1)), 6),
            "p_wilcoxon": float(row5["p_wilcoxon"]),
            "n_down": n_down,
            "n_up": n_up,
            "n_tie": 18 - n_down - n_up,
            "min": round(float(min(pre.min(), post.min())), 6),
            "max": round(float(max(pre.max(), post.max())), 6),
            "display_annotation": "p = 0.011",
            "mouse_level": {
                "n_mice": 10,
                "mean_change": round(float(mouse["mean_change_after_minus_before"]), 6),
                "paired_t": round(float(mouse["paired_t"]), 6),
                "paired_p": float(mouse["paired_p"]),
                "paired_p_scientific": f"{float(mouse['paired_p']):.6e}",
                "wilcoxon_p": float(mouse["wilcoxon_p"]),
                "n_down": int(mouse["n_decrease"]),
                "n_up": int(mouse["n_increase"]),
                "note": "Mouse-level sensitivity (10 mice, mouse inferred from islet ID prefix): P = 0.065, not < 0.05; report alongside islet-level P = 0.011.",
            },
            "manual_xlsx_primary": {
                "paired_t": round(float(manual["paired_t"]), 6),
                "paired_p": float(manual["paired_p"]),
                "paired_p_scientific": f"{float(manual['paired_p']):.6e}",
                "n_down": int(manual["n_down"]),
                "note": "Manual xlsx-based primary test (rounded source values): 18/18 down, P = 3.29e-07.",
            },
            "manual_vs_auto_pearson_r": {
                "pre": round(corr_map["manual_pre vs knn_pre"], 6),
                "post": round(corr_map["manual_post vs knn_post"], 6),
                "drop": round(corr_map["manual_drop vs knn_drop"], 6),
            },
            "slow_oscillation_qc": {
                "n_removed_total": 109,
                "n_removed_10G": 47,
                "n_removed_abla": 62,
                "n_islets_affected": 14,
            },
            "box_statistics": "median / IQR; whiskers = full range (whis=(0,100)); points = islets; connectors = paired islets",
        },
    }


def load_s7b() -> dict:
    """S7B K-score (k = 5), 18 islets."""
    vals = _load_s7b_common()
    k5 = vals["k5"]
    return {
        "k": 5,
        "n": 18,
        "islets": k5["islet"].tolist(),
        "score_pre": [round(float(v), 6) for v in k5["score_pre"]],
        "score_post": [round(float(v), 6) for v in k5["score_post"]],
        "change_post_minus_pre": [round(float(v), 6) for v in (k5["score_post"] - k5["score_pre"])],
        "stats": vals["k5_stats"],
        "k_sweep": vals["sweep"],
    }


# ---------------------------------------------------------------------------
# Plotting: S7A grid
# ---------------------------------------------------------------------------
def render_s7a(vals: dict) -> dict:
    """FigS7A - 18 per-islet WIS before/after panels in a 4x5 grid."""
    panels = pd.read_csv(A_PANELS_CSV)
    mapping = pd.read_csv(A_MAP_CSV).sort_values("panel").reset_index(drop=True)

    with plt.rc_context(RC_S7A):
        fig = plt.figure(figsize=FIGSIZE_S7A)
        for idx, row in mapping.iterrows():
            r, c = divmod(idx, A_NCOLS)
            left = A_LEFT0 + c * A_COL_STEP
            top = A_TOP0 + r * A_ROW_STEP
            bottom_in = FIGSIZE_S7A[1] - top - A_AX_H
            ax = fig.add_axes([left / FIGSIZE_S7A[0], bottom_in / FIGSIZE_S7A[1],
                               A_AX_W / FIGSIZE_S7A[0], A_AX_H / FIGSIZE_S7A[1]])
            d = panels[panels["panel"] == int(row["panel"])].sort_values("site")
            sites = d["site"].astype(int).to_numpy()
            before = d["before_fraction"].to_numpy(float)
            after = d["after_fraction"].to_numpy(float)
            is_target = d["is_target"].astype(str).str.lower() == "true"
            target_sites = set(sites[is_target.to_numpy()])

            w = 0.38
            ax.bar(sites - w / 2, before, w, color=BLUE, edgecolor="black",
                   linewidth=0.5, zorder=2)
            ax.bar(sites + w / 2, after, w, color=RED, edgecolor="black",
                   linewidth=0.5, zorder=2)

            ax.set_ylim(0.0, 1.0)
            ax.set_yticks([0.0, 0.5, 1.0])
            ax.set_yticklabels(["0%", "50%", "100%"])
            ax.set_xticks(sites)
            ax.set_xticklabels([str(s) for s in sites])
            for tick, s in zip(ax.get_xticklabels(), sites):
                if int(s) in target_sites:
                    tick.set_color(TARGET_RED)
                    tick.set_fontweight("bold")
            ax.set_title(str(int(row["panel"])), fontsize=12, fontweight="bold", pad=5)
            for sp in ["top", "right"]:
                ax.spines[sp].set_visible(False)
            ax.tick_params(axis="both", direction="out", length=3.5, width=0.7, pad=2,
                           labelsize=9)
            if c == 0:
                ax.set_ylabel("Fraction of waves", fontsize=9.5, labelpad=3)
            if c > 0:
                ax.tick_params(axis="y", labelleft=True)

        # Last two grid slots (row 4, cols 4-5) stay empty: S7B is drawn separately.
        # (Nothing is added there; the final page places S7B in those slots.)

        # Final-style two-colour title, centred over the grid.
        grid_center_x = (A_LEFT0 + (A_NCOLS - 1) * A_COL_STEP + A_AX_W) / 2.0 / FIGSIZE_S7A[0]
        add_multicolor_title(fig, S7A_TITLE_SEGMENTS, fontsize=20,
                             x=grid_center_x, y=1.0 - 0.30 / FIGSIZE_S7A[1])

        # Final-style legend, bottom left below the grid.
        handles = [
            Patch(facecolor=BLUE, edgecolor="black", linewidth=0.55, label="Before ablation"),
            Patch(facecolor=RED, edgecolor="black", linewidth=0.55, label="After ablation"),
        ]
        fig.legend(handles=handles, loc="lower left",
                   bbox_to_anchor=(0.75 / FIGSIZE_S7A[0], 0.14 / FIGSIZE_S7A[1]),
                   ncol=2, frameon=False, fontsize=11.5, borderaxespad=0.0,
                   handlelength=1.65, handleheight=0.95, handletextpad=0.5,
                   columnspacing=1.7)

        meta = {
            "figsize_in": list(FIGSIZE_S7A),
            "title": "".join(s for s, _ in S7A_TITLE_SEGMENTS),
            "title_color_parts": {"before": BLUE, "after": RED},
            "ylabel": "Fraction of waves",
            "x": "wave-initiation site number (target site(s) in red bold)",
            "panel_numbers": "1-18 in cohort order; mapping in S7A_panel_to_islet.csv",
            "n_panels": 18,
            "n_islet_site_rows": vals["n_islet_site_rows"],
            "scale": "common 0-100% y axis for all panels (final style)",
            "bar_colors": {"before": BLUE, "after": RED},
            "target_tick_color": TARGET_RED,
            "annotation_style": (
                "final-like 4x5 per-islet grid, common 0-100% scale, before/after bars, "
                "target sites red bold, bold panel numbers 1-18, two-colour title, bottom-left "
                "legend. The final page places S7B in the last two empty slots; this standalone "
                "S7A leaves them empty and S7B is rendered separately."
            ),
            "no_inferential_test": True,
        }
        files = save_panel(fig, "FigS7A", meta)
    return {"files": files, "values": vals, "meta": meta}


# ---------------------------------------------------------------------------
# Plotting: S7B K-score (k = 5)
# ---------------------------------------------------------------------------
def render_s7b(vals: dict) -> dict:
    """FigS7B - K-score (k = 5) before vs after ablation, paired box-whisker."""
    k5 = pd.read_csv(B_K5_CSV).set_index("islet").loc[vals["islets"]].reset_index()
    pre = k5["score_pre"].to_numpy(float)
    post = k5["score_post"].to_numpy(float)
    ymax = float(max(pre.max(), post.max()))
    ymin = float(min(pre.min(), post.min()))

    with plt.rc_context(RC_S7B):
        fig = plt.figure(figsize=FIGSIZE_S7B)
        left, bottom, width, height = AX_S7B
        ax = fig.add_axes([left / FIGSIZE_S7B[0], bottom / FIGSIZE_S7B[1],
                           width / FIGSIZE_S7B[0], height / FIGSIZE_S7B[1]])

        for i, (v, col) in enumerate(((pre, PRE_GREY), (post, POST_TEAL))):
            ax.boxplot(
                [v], positions=[i], widths=0.4, whis=(0, 100), showfliers=False,
                patch_artist=True, zorder=2,
                boxprops=dict(facecolor=col, edgecolor=col, alpha=0.22, linewidth=1.6),
                medianprops=dict(color=col, linewidth=2.2),
                whiskerprops=dict(color=col, linewidth=1.4),
                capprops=dict(color=col, linewidth=1.4),
            )

        # One fixed jitter offset per islet, used for both ends of its connector
        # (same construction as the archived script, seed 7).
        rng = np.random.default_rng(7)
        jit = rng.uniform(-0.05, 0.05, size=len(pre))
        x_pre, x_post = 0.0 + jit, 1.0 + jit
        for xa, xb, a, b in zip(x_pre, x_post, pre, post):
            ax.plot([xa, xb], [a, b], color="0.45", lw=0.8, alpha=0.45, zorder=1,
                    solid_capstyle="round")
        for x, v, col in ((x_pre, pre, PRE_GREY), (x_post, post, POST_TEAL)):
            ax.scatter(x, v, s=30, facecolor="white", edgecolor=col, linewidth=1.1, zorder=3)

        ax.axhline(0, color="0.6", lw=0.9, zorder=0)

        # Final-style bracket at the top and "p = 0.011" (exact P in README/report).
        add_bracket(ax, 0.0, 1.0, ymax + 0.03, 0.03, vals["stats"]["display_annotation"],
                    ymax + 0.065, fontsize=12)
        ax.set_ylim(ymin - 0.05, ymax + 0.18)
        ax.set_xlim(-0.5, 1.5)

        ax.set_xticks([0.0, 1.0])
        ax.set_xticklabels(["10G (pre)", "Ablation (post)"])
        ax.set_yticks([-0.2, 0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
        ax.set_yticklabels([f"{v:.1f}" for v in [-0.2, 0.0, 0.2, 0.4, 0.6, 0.8, 1.0]])
        ax.set_ylabel("K-Score, k = 5")
        ax.set_title("Wave-origin proximity to ablated \u03b4 cells", fontsize=15, pad=12)
        for sp in ["top", "right"]:
            ax.spines[sp].set_visible(False)
        ax.tick_params(direction="out", pad=2)

        meta = {
            "figsize_in": list(FIGSIZE_S7B),
            "title": "Wave-origin proximity to ablated \u03b4 cells",
            "xlabel": None,
            "ylabel": "K-Score, k = 5",
            "xticklabels": ["10G (pre)", "Ablation (post)"],
            "yticks": [-0.2, 0.0, 0.2, 0.4, 0.6, 0.8, 1.0],
            "bracket": "p = 0.011",
            "exact_p_value": vals["stats"]["p_value"],
            "exact_t": vals["stats"]["paired_t"],
            "df": vals["stats"]["df"],
            "n": 18,
            "n_down": vals["stats"]["n_down"],
            "n_up": vals["stats"]["n_up"],
            "colors": {"pre": PRE_GREY, "post": POST_TEAL},
            "annotation_style": (
                "final-like: paired full-range box-whisker (median/IQR; whiskers 0-100%), "
                "open points, grey connectors, zero line, bracket 'p = 0.011', title and "
                "y-label mirrored from the final panel"
            ),
            "box_statistics": vals["stats"]["box_statistics"],
        }
        files = save_panel(fig, "FigS7B", meta)
    return {"files": files, "values": vals, "meta": meta}


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main() -> int:
    print("=" * 78)
    print("Figure S7 single-panel render (S7A grid, S7B K-score)")
    print(f"Figure_3 root : {FIG_ROOT}")
    print(f"Output dir    : {PANELS}")
    print(f"Python {platform.python_version()} | matplotlib {matplotlib.__version__} | "
          f"numpy {np.__version__} | pandas {pd.__version__} | scipy {scipy.__version__}")
    print("=" * 78)

    inputs = [
        A_PANELS_CSV, A_MAP_CSV, C_ISLETS_CSV,
        B_K5_CSV, B_ALLK_CSV, B_STATS_CSV, B_MOUSE_CSV, B_MANUAL_CSV, B_CORR_CSV,
        QC_SLOW_CSV,
    ]
    before_hash = {p: sha256_file(p) for p in inputs}

    vals_a = load_s7a()
    vals_b = load_s7b()

    print("\n[FigS7A] per-islet wave-initiation-site distribution (18 panels, common 0-100%)")
    print(f"  panels: {vals_a['n_panels']} | islet x site rows: {vals_a['n_islet_site_rows']} | "
          f"waves before/after: {vals_a['wave_counts']['n_before_total']}/"
          f"{vals_a['wave_counts']['n_after_total']}")
    print(f"  max before/after sum deviation from 1: {vals_a['max_before_after_sum_deviation']:.2e}")
    print(f"  max target-fraction deviation vs 3C: {vals_a['max_target_fraction_vs_3C_deviation']:.2e}")
    for r in vals_a["panels"]:
        print(f"    panel {r['panel']:2d} = {r['islet']:9s} target={r['target_sites']:4s} "
              f"sites={r['n_sites']} waves {r['n_before']}/{r['n_after']}")

    st = vals_b["stats"]
    print("\n[FigS7B] K-score (k = 5) wave-origin proximity to ablated delta cells (18 islets)")
    print(f"  n = {st['n']} | mean pre {st['mean_pre']:.4f} -> post {st['mean_post']:.4f} | "
          f"median {st['median_pre']:.4f} -> {st['median_post']:.4f}")
    print(f"  mean change {st['mean_change']:+.4f} | paired t = {st['paired_t']:.6f}, df = {st['df']}, "
          f"P = {st['p_value']:.6e} | Wilcoxon P = {st['p_wilcoxon']:.6e} | "
          f"{st['n_down']}/{st['n']} down | dz = {st['cohen_dz']:.4f}")
    print(f"  panel annotation: {st['display_annotation']}")
    print(f"  mouse-level sensitivity: n = 10, P = {st['mouse_level']['paired_p']:.6e}, "
          f"{st['mouse_level']['n_down']}/10 down")
    print(f"  manual xlsx-based primary: P = {st['manual_xlsx_primary']['paired_p']:.6e}, 18/18 down")
    print(f"  slow-oscillation QC removed: {st['slow_oscillation_qc']['n_removed_total']} records "
          f"({st['slow_oscillation_qc']['n_removed_10G']} pre, {st['slow_oscillation_qc']['n_removed_abla']} post; "
          f"{st['slow_oscillation_qc']['n_islets_affected']} islets)")
    print("  k-sweep sensitivity (tables only; not rendered):")
    for r in vals_b["k_sweep"]:
        print(f"    k={r['k']:>2d}: mean change {r['mean_change']:+.4f} "
              f"(95% CI {r['ci95_low']:+.4f} to {r['ci95_high']:+.4f}) | "
              f"P = {r['p_ttest']:.6e} | {r['down']}/18 down")

    results = {
        "FigS7A": render_s7a(vals_a),
        "FigS7B": render_s7b(vals_b),
    }

    print("\nFiles written:")
    for panel, res in results.items():
        for ext in ("pdf", "png", "svg"):
            f = res["files"][ext]
            extra = ""
            if ext == "png":
                extra = f" ({f['width_px']}x{f['height_px']} px @ {f['dpi']} dpi)"
            elif ext == "pdf":
                extra = f" (pages={f['pages']})"
            print(f"  {f['path']:22s} {f['bytes']:>8d} bytes{extra}  sha256={f['sha256'][:16]}...")

    after_hash = {p: sha256_file(p) for p in inputs}
    assert after_hash == before_hash, "an input table changed during rendering"

    print("Done.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
