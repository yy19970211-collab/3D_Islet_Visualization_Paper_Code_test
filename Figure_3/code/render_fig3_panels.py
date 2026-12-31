"""Render the Figure 3 statistical panels 3B, 3C and 3D.

Reads the final plot-ready and statistics tables from ``results/tables/`` and
writes, per panel:

    results/panels/Fig3B/Fig3B.pdf  / .png (300 dpi) / .svg   representative-islet bars
    results/panels/Fig3C/Fig3C.pdf  / .png (300 dpi) / .svg   paired targeted-site occupancy (n = 18)
    results/panels/Fig3D/Fig3D.pdf  / .png (300 dpi) / .svg   paired competitor occupancy (n = 15)

Panel letters (B/C/D) are intentionally not embedded: the file name identifies
the panel and the composite adds letters.  Annotations are computed from the
inputs and asserted against the result tables.  The plotting logic and styling
are unchanged from the reference renderer; only paths and output
locations were adapted.

Run from anywhere:
    python Figure_3/code/render_fig3_panels.py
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
from matplotlib.colors import to_rgba
from matplotlib.patches import Patch
from scipy.stats import ttest_rel, wilcoxon

FIG_ROOT = Path(__file__).resolve().parents[1]  # .../Figure_3
PANELS = FIG_ROOT / "results" / "panels"

# ---------------------------------------------------------------------------
# Paths (all inputs are read-only)
# ---------------------------------------------------------------------------
PLOT = FIG_ROOT / "results" / "tables"
STATS = PLOT

B_SITES_CSV = PLOT / "3B_WIS_site_fractions.csv"
B_GROUPED_CSV = PLOT / "3B_WIS_grouped_fractions.csv"
B_SUMMARY_CSV = STATS / "3B_representative_islet_summary.csv"

C_ISLETS_CSV = PLOT / "3C_targeted_site_per_islet.csv"
C_TESTS_CSV = STATS / "3C_targeted_site_paired_tests.csv"
D_ISLETS_CSV = PLOT / "3D_competitor_per_islet.csv"
D_TESTS_CSV = STATS / "3D_competitor_paired_tests.csv"
D_CLOSURE_CSV = STATS / "3D_closure_consistency_summary.csv"
SUMMARY_PLOT_CSV = PLOT / "3CD_summary_plot_table.csv"
COMPOSITION_CSV = STATS / "3CD_post_ablation_wave_composition.csv"

# ---------------------------------------------------------------------------
# Panel style: colours, fonts and sizes follow the reference panels; the
# blue/red bar colours are the ThermometerColors[0.1]/[0.9] values.
# ---------------------------------------------------------------------------
BLUE = "#4556E5"          # before ablation (final bar/fill colour)
RED = "#B24348"           # after ablation (final bar/fill colour)
TEXT = "#000000"          # final axis/title text
ANNOT_TEXT = "#231815"    # final 3B annotation text (warm black)
ARROW_GREY = "#B3B3B3"    # final 3B annotation arrows
CONNECTOR = "#C0C0C0"     # final 3C/3D paired-line grey
ZERO_GREY = "0.62"

PNG_DPI = 300

# Final Figure 3 panel sizes (inches), measured from the final PDF bounding boxes:
#   3B bars  ~ 4.66 x 4.70 in ; title 20 pt, annotations 16 pt, legend 11.2 pt,
#                               axis labels/ticks 13 pt (smaller than 3C/3D, as in final)
#   3C/3D    ~ 6.00 x 4.55 in ; title 20 pt, labels/ticks/value labels 16 pt
FIGSIZE_3B = (4.66, 4.70)
FIGSIZE_PAIRED = (6.00, 4.55)

BASE_RC = {
    "font.family": "Arial",
    "font.size": 16,
    "axes.labelsize": 16,
    "axes.titlesize": 20,
    "xtick.labelsize": 16,
    "ytick.labelsize": 16,
    "axes.linewidth": 0.9,
    "xtick.major.width": 0.9,
    "ytick.major.width": 0.9,
    "xtick.major.size": 3.5,
    "ytick.major.size": 3.5,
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

# 3B geometry in inches inside a 4.66 x 4.70 in figure (axes 3.06 x 2.98 in).
# Final content: left margin ~0.66 in for y-label + ticks; right margin ~0.85 in
# so the "pre-existing wave regions" annotation can run past the axes edge.
AX_3B = (0.72, 0.52, 3.06, 2.98)
# 3C/3D geometry in inches inside a 6.00 x 4.55 in figure (axes 4.90 x 3.15 in).
AX_PAIRED = (0.75, 0.58, 4.90, 3.15)

# Paired-panel y axis: full range of both groups is 0-100%; the final panel
# expands the axis to ~123% to hold the bracket and p-value above the data.
PAIRED_YLIM = (-0.08, 1.23)
PAIRED_YTICKS = [0.0, 0.5, 1.0]
PAIRED_YTICKLABELS = ["0%", "50%", "100%"]
PAIRED_XLIM = (-0.6, 1.6)
# Final panel geometry: bracket horizontal at 118.4%, legs down to ~113.4%;
# p-value baseline at ~119.5%; group value labels ~4.5% above each group max.
BRACKET_Y = 1.184
BRACKET_LEG = 0.050
P_TEXT_Y = 1.212
VALUE_LABEL_GAP = 0.045

# 3B geometry: bars pegged left/right of each site tick, touching at the tick
# (before spans [x-0.46, x], after spans [x, x+0.46]); y range 0-95%.
B_BAR_WIDTH = 0.46
B_BAR_OFFSET = 0.23
B_YLIM = (0.0, 0.95)
B_YTICKS = [0.0, 0.4, 0.8]
B_YTICKLABELS = ["0%", "40%", "80%"]
B_XLIM = (0.5, 6.5)
B_ANNOT_1 = "Region1:\n\u03b4-cell ablated region"
B_ANNOT_2 = "Region 2,3:\npre-existing wave regions"
# Final annotation anchors in data coordinates (site ticks at x = 1..6).
B_ANNOT_1_XY = (1.73, 0.918)
B_ANNOT_2_XY = (3.05, 0.675)
B_ARROW_1 = ((1.64, 0.820), (1.29, 0.690))  # (tail, tip)
B_ARROW_2 = ((2.99, 0.575), (2.58, 0.432))  # (tail, tip)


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
    # Output sanity checks (fail loudly on a truncated/corrupt write).
    with open(outdir / f"{stem}.pdf", "rb") as fh:
        assert fh.read(5) == b"%PDF-", f"bad PDF header: {stem}"
    svg_head = (outdir / f"{stem}.svg").read_text(encoding="utf-8")[:400]
    assert "<svg" in svg_head, f"bad SVG header: {stem}"
    out["pdf"]["pages"] = pdf_page_count(outdir / f"{stem}.pdf")
    out["figsize_in"] = panel_meta["figsize_in"]
    return out


def add_bracket(ax, x1: float, x2: float, y: float, h: float, text: str,
                text_y: float, fontsize: float = 16) -> None:
    """Final-style significance bracket (horizontal line with short downward legs)."""
    ax.plot([x1, x1, x2, x2], [y - h, y, y, y - h], color="#1a1a1a", lw=1.0,
            clip_on=False, solid_capstyle="butt", zorder=6)
    ax.text((x1 + x2) / 2.0, text_y, text, ha="center", va="baseline",
            fontsize=fontsize, color=TEXT, clip_on=False, zorder=6)


# ---------------------------------------------------------------------------
# Values: load final tables and verify them before plotting
# ---------------------------------------------------------------------------
def load_fig3b() -> dict:
    """3B representative islet Islet_1_1, initiation-region occupancy (n = 1)."""
    sites = pd.read_csv(B_SITES_CSV).sort_values("site").reset_index(drop=True)
    grouped = pd.read_csv(B_GROUPED_CSV).reset_index(drop=True)
    summary = pd.read_csv(B_SUMMARY_CSV).iloc[0]

    before = sites["before_fraction"].to_numpy(float)
    after = sites["after_fraction"].to_numpy(float)

    # Current-value assertions against the result tables.
    assert sites["site"].astype(int).tolist() == [1, 2, 3, 4, 5, 6], sites["site"].tolist()
    assert np.allclose(
        before,
        [0.8910891089108911, 0.06930693069306931, 0.039603960396039604, 0.0, 0.0, 0.0],
        atol=1e-12,
    ), before
    assert np.allclose(
        after,
        [0.0, 0.5159574468085106, 0.02127659574468085, 0.2074468085106383,
         0.18085106382978725, 0.07446808510638298],
        atol=1e-12,
    ), after
    assert abs(before.sum() - 1.0) < 1e-12 and abs(after.sum() - 1.0) < 1e-12
    assert float(sites["before_count"].sum()) == 101.0
    assert float(sites["after_count"].sum()) == 94.0

    # Cross-check the grouped table and the representative-islet summary.
    exp_before_grp = [0.8910891089108911, 0.10891089108910892, 0.0]
    exp_after_grp = [0.0, 0.5372340425531915, 0.46276595744680854]
    assert np.allclose(grouped["before_fraction"].to_numpy(float), exp_before_grp, atol=1e-12)
    assert np.allclose(grouped["after_fraction"].to_numpy(float), exp_after_grp, atol=1e-12)
    assert int(summary["n_before"]) == 101 and int(summary["n_after"]) == 94
    assert abs(float(summary["target_before"]) - before[0]) < 1e-12
    assert abs(float(summary["target_after"]) - after[0]) < 1e-12
    assert abs(float(summary["preexisting_nontarget_after"]) - exp_after_grp[1]) < 1e-12
    assert abs(float(summary["newly_emerged_after"]) - exp_after_grp[2]) < 1e-12
    assert abs(float(summary["entropy_before"]) - 0.415621320627491) < 1e-9
    assert abs(float(summary["entropy_after"]) - 1.252324372351614) < 1e-9
    assert str(summary["islet"]) == "Islet_1_1"

    return {
        "islet": "Islet_1_1",
        "n_before": 101,
        "n_after": 94,
        "sites": [int(s) for s in sites["site"]],
        "before": before.tolist(),
        "after": after.tolist(),
        "before_pct": [round(float(v) * 100.0, 2) for v in before],
        "after_pct": [round(float(v) * 100.0, 2) for v in after],
        "grouped": {
            "targeted_site_1": {"before": exp_before_grp[0], "after": exp_after_grp[0]},
            "pre_existing_sites_2_3": {"before": exp_before_grp[1], "after": exp_after_grp[1]},
            "newly_emerged_sites_4_6": {"before": exp_before_grp[2], "after": exp_after_grp[2]},
        },
        "entropy_before": float(summary["entropy_before"]),
        "entropy_after": float(summary["entropy_after"]),
    }


def _paired_panel_values(islets: pd.DataFrame, tests: pd.DataFrame, value_cols: tuple[str, str],
                         label: str, expected_n: int, expected_down: int) -> dict:
    """Shared loader/validator for the 3C and 3D paired panels."""
    before = islets[value_cols[0]].to_numpy(float)
    after = islets[value_cols[1]].to_numpy(float)
    assert len(islets) == expected_n, (label, len(islets))

    ttest = ttest_rel(after, before)
    t_stat = float(ttest.statistic)
    p_value = float(ttest.pvalue)
    df = int(expected_n - 1)
    n_down = int((after < before).sum())
    n_up = int((after > before).sum())
    assert n_down == expected_down, (label, n_down)

    # Cross-check the curated statistics table, which is the authority for the
    # values printed in README/report; fail loudly if the tables drift apart.
    row = tests.iloc[0]
    assert int(row["n"]) == expected_n, row["n"]
    assert abs(float(row["paired_t"]) - t_stat) < 1e-9, (row["paired_t"], t_stat)
    assert abs(float(row["paired_p"]) - p_value) < 1e-16, (row["paired_p"], p_value)
    assert abs(float(row["before_mean"]) - before.mean()) < 1e-12
    assert abs(float(row["after_mean"]) - after.mean()) < 1e-12
    assert abs(float(row["before_median"]) - np.median(before)) < 1e-12
    assert abs(float(row["after_median"]) - np.median(after)) < 1e-12
    assert int(row["n_decrease"]) == n_down and int(row["n_increase"]) == n_up
    # Verify the Wilcoxon p-value too (recomputed from the per-islet table).
    w = wilcoxon(after, before)
    assert abs(float(row["wilcoxon_p"]) - float(w.pvalue)) < 1e-9, (row["wilcoxon_p"], w.pvalue)

    return {
        "n": expected_n,
        "islets": islets["islet"].tolist(),
        "before": before.tolist(),
        "after": after.tolist(),
        "before_pct": [round(float(v) * 100.0, 4) for v in before],
        "after_pct": [round(float(v) * 100.0, 4) for v in after],
        "median_before_pct": round(float(np.median(before)) * 100.0, 4),
        "median_after_pct": round(float(np.median(after)) * 100.0, 4),
        "mean_before_pct": round(float(before.mean()) * 100.0, 4),
        "mean_after_pct": round(float(after.mean()) * 100.0, 4),
        "median_labels": [f"{np.median(before) * 100.0:.1f}%", f"{np.median(after) * 100.0:.1f}%"],
        "paired_t": t_stat,
        "df": df,
        "p_value": p_value,
        "p_value_scientific": f"{p_value:.6e}",
        "cohen_dz": float(row["cohen_dz"]),
        "ci95_change_pct": [round(float(row["ci95_low"]) * 100.0, 4),
                            round(float(row["ci95_high"]) * 100.0, 4)],
        "mean_change_pct": round(float(row["mean_change_after_minus_before"]) * 100.0, 4),
        "wilcoxon_p": float(row["wilcoxon_p"]),
        "sign_test_p": float(row["two_sided_sign_test_p"]),
        "n_down": n_down,
        "n_up": n_up,
        "n_tie": expected_n - n_down - n_up,
        "min_before": float(before.min()),
        "min_after": float(after.min()),
        "max_before": float(before.max()),
        "max_after": float(after.max()),
        "q1_before": float(np.percentile(before, 25)),
        "q3_before": float(np.percentile(before, 75)),
        "q1_after": float(np.percentile(after, 25)),
        "q3_after": float(np.percentile(after, 75)),
        "box_statistics": "median / IQR (matplotlib linear quartiles); whiskers = full range",
    }


def load_fig3c() -> dict:
    """3C targeted delta-associated WI occupancy, n = 18 islets (10 mice)."""
    islets = pd.read_csv(C_ISLETS_CSV).sort_values("islet").reset_index(drop=True)
    tests = pd.read_csv(C_TESTS_CSV)
    vals = _paired_panel_values(islets, tests, ("target_before", "target_after"),
                                "3C", expected_n=18, expected_down=18)

    # Cross-check the shared summary plot table and exact label rounding.
    summary = pd.read_csv(SUMMARY_PLOT_CSV)
    row = summary[summary["panel"] == "3C"].iloc[0]
    assert int(row["n"]) == 18
    assert abs(float(row["before_median"]) - np.median(islets["target_before"])) < 1e-12
    assert abs(float(row["after_median"]) - np.median(islets["target_after"])) < 1e-12
    assert abs(float(row["paired_t_p"]) - vals["p_value"]) < 1e-16
    assert int(row["n_decrease"]) == 18 and int(row["n_increase"]) == 0
    assert vals["median_labels"] == ["46.9%", "0.0%"], vals["median_labels"]
    assert vals["p_value"] < 0.001 and vals["p_value"] > 1e-7
    # Final panel prints "p < 0.001" for P = 3.58e-07; that is the annotation.
    vals["annotation_p"] = "p < 0.001"
    vals["displayed_median_labels"] = ["46.9%", "0.0%"]
    vals["is_target"] = True
    return vals


def load_fig3d() -> dict:
    """3D strongest pre-existing (baseline-defined) competitor occupancy, n = 15."""
    islets = pd.read_csv(D_ISLETS_CSV).sort_values("islet").reset_index(drop=True)
    tests = pd.read_csv(D_TESTS_CSV)
    vals = _paired_panel_values(islets, tests, ("competitor_before", "competitor_after"),
                                "3D", expected_n=15, expected_down=2)

    # Cross-check the shared summary plot table and exact label rounding.
    summary = pd.read_csv(SUMMARY_PLOT_CSV)
    row = summary[summary["panel"] == "3D"].iloc[0]
    assert int(row["n"]) == 15
    assert abs(float(row["before_median"]) - np.median(islets["competitor_before"])) < 1e-12
    assert abs(float(row["after_median"]) - np.median(islets["competitor_after"])) < 1e-12
    assert abs(float(row["paired_t_p"]) - vals["p_value"]) < 1e-16
    assert int(row["n_increase"]) == 13 and int(row["n_decrease"]) == 2
    assert vals["median_labels"] == ["25.6%", "54.5%"], vals["median_labels"]
    assert abs(vals["p_value"] - 0.0019829052444895042) < 1e-16
    assert int(islets["islet"].nunique()) == 15
    # The 15-islet competitor set is defined by baseline competitors; three of the
    # 18-islet cohort are omitted by definition (Islet_3_1, Islet_4_1, Islet_6_1).
    excluded = {"Islet_3_1", "Islet_4_1", "Islet_6_1"}
    assert excluded.isdisjoint(set(islets["islet"]))

    # Compositional-closure consistency check (not drawn on the panel).
    closure = pd.read_csv(D_CLOSURE_CSV).iloc[0]
    assert int(closure["n"]) == 15
    assert abs(float(closure["observed_mean_after"]) - float(np.mean(islets["competitor_after"]))) < 1e-12
    assert abs(float(closure["closure_expected_mean_after"]) - 0.5113155628362205) < 1e-12
    assert abs(float(closure["observed_minus_closure_mean"]) - 0.009359000900515486) < 1e-12
    assert abs(float(closure["paired_p"]) - 0.876310757304685) < 1e-12
    assert int(closure["closure_expected_n_increase"]) == 15
    assert int(closure["observed_n_increase"]) == 13

    comp = pd.read_csv(COMPOSITION_CSV).set_index("metric")
    new_site_share = float(comp.loc["post_new_site_weight", "fraction"])
    assert abs(new_site_share - 0.24431818181818182) < 1e-12
    new_site_share_competitor15 = float(comp.loc["post_new_site_weight_competitor15", "fraction"])

    vals["annotation_p"] = "p = 0.002"
    vals["displayed_median_labels"] = ["25.6%", "54.5%"]
    vals["closure_consistency"] = {
        "observed_mean_after": float(closure["observed_mean_after"]),
        "closure_expected_mean_after": float(closure["closure_expected_mean_after"]),
        "observed_minus_closure": float(closure["observed_minus_closure_mean"]),
        "ci95_low": float(closure["ci95_low"]),
        "ci95_high": float(closure["ci95_high"]),
        "paired_t": float(closure["paired_t"]),
        "paired_p": float(closure["paired_p"]),
        "closure_expected_n_increase": int(closure["closure_expected_n_increase"]),
        "observed_n_increase": int(closure["observed_n_increase"]),
        "note": (
            "Observed competitor increase is statistically indistinguishable from "
            "compositional closure (target removal + renormalisation); not evidence of "
            "selective reallocation to pre-existing sites."
        ),
    }
    vals["new_site_share_after"] = new_site_share
    vals["new_site_share_after_competitor15"] = new_site_share_competitor15
    vals["n_excluded_by_definition"] = 3
    return vals


# ---------------------------------------------------------------------------
# Plotting
# ---------------------------------------------------------------------------
def render_fig3b(vals: dict) -> dict:
    """Fig3B - representative islet (Islet_1_1) initiation-region occupancy bars."""
    x = np.arange(1, 7, dtype=float)
    before = np.asarray(vals["before"])
    after = np.asarray(vals["after"])

    rc_3b = {
        **BASE_RC,
        "font.size": 13,
        "axes.labelsize": 13,
        "xtick.labelsize": 13,
        "ytick.labelsize": 13,
        "xtick.major.size": 3.0,
        "ytick.major.size": 3.0,
        "legend.fontsize": 11.2,
    }
    with plt.rc_context(rc_3b):
        fig = plt.figure(figsize=FIGSIZE_3B)
        left, bottom, width, height = AX_3B
        ax = fig.add_axes([left / FIGSIZE_3B[0], bottom / FIGSIZE_3B[1],
                           width / FIGSIZE_3B[0], height / FIGSIZE_3B[1]])
        ax.bar(x - B_BAR_OFFSET, before, B_BAR_WIDTH, color=BLUE, edgecolor="black",
               linewidth=0.6, label="before ablation", zorder=2)
        ax.bar(x + B_BAR_OFFSET, after, B_BAR_WIDTH, color=RED, edgecolor="black",
               linewidth=0.6, label="after ablation", zorder=2)

        # Final-style region annotations and grey arrows (sites 4-6 newly emerged
        # remain unlabelled, exactly as in the final panel).
        ax.text(*B_ANNOT_1_XY, B_ANNOT_1, ha="left", va="top", fontsize=16,
                color=ANNOT_TEXT, linespacing=1.10, zorder=5)
        ax.annotate(
            "", xy=B_ARROW_1[1], xytext=B_ARROW_1[0],
            arrowprops=dict(arrowstyle="-|>", color=ARROW_GREY, lw=2.2,
                            mutation_scale=15, shrinkA=0, shrinkB=0,
                            joinstyle="miter", capstyle="round"),
            zorder=4,
        )
        ax.text(*B_ANNOT_2_XY, B_ANNOT_2, ha="left", va="top", fontsize=16,
                color=ANNOT_TEXT, linespacing=1.10, zorder=5)
        ax.annotate(
            "", xy=B_ARROW_2[1], xytext=B_ARROW_2[0],
            arrowprops=dict(arrowstyle="-|>", color=ARROW_GREY, lw=2.2,
                            mutation_scale=15, shrinkA=0, shrinkB=0,
                            joinstyle="miter", capstyle="round"),
            zorder=4,
        )

        ax.set_xlim(*B_XLIM)
        ax.set_ylim(*B_YLIM)
        ax.set_xticks(x)
        ax.set_xticklabels([str(s) for s in vals["sites"]])
        ax.set_yticks(B_YTICKS)
        ax.set_yticklabels(B_YTICKLABELS)
        ax.set_xlabel("Initiation region")
        ax.set_ylabel("Wave Initiation fraction", labelpad=2)
        ax.set_title("Initiation-region occupancy", fontsize=20, pad=54)
        for s in ["top", "right"]:
            ax.spines[s].set_visible(False)
        ax.tick_params(direction="out", pad=2)
        ax.tick_params(axis="x", pad=4)
        ax.legend(loc="upper right", bbox_to_anchor=(1.072, 1.037),
                  frameon=False, fontsize=11.2, borderaxespad=0.0,
                  handlelength=2.0, handleheight=0.75, labelspacing=0.5,
                  handletextpad=0.8)

        meta = {
            "figsize_in": list(FIGSIZE_3B),
            "title": "Initiation-region occupancy",
            "xlabel": "Initiation region",
            "ylabel": "Wave Initiation fraction",
            "yticks": B_YTICKLABELS,
            "annotations": [B_ANNOT_1, B_ANNOT_2],
            "annotation_style": (
                "final-like: site-level before/after bars (blue/red), grey region "
                "arrows, legend upper right; sites 4-6 (newly emerged) unlabelled as "
                "in the final panel -> caption must identify them"
            ),
            "bar_colors": {"before": BLUE, "after": RED},
            "no_inferential_test": True,
        }
        files = save_panel(fig, "Fig3B", meta)
    return {"files": files, "values": vals, "meta": meta}


def _render_paired_panel(vals: dict, stem: str, title: str) -> dict:
    """Shared final-like paired before/after box-whisker panel for Fig3C / Fig3D."""
    before = np.asarray(vals["before"])
    after = np.asarray(vals["after"])
    groups = [("before ablation", before, BLUE), ("after ablation", after, RED)]

    with plt.rc_context(BASE_RC):
        fig = plt.figure(figsize=FIGSIZE_PAIRED)
        left, bottom, width, height = AX_PAIRED
        ax = fig.add_axes([left / FIGSIZE_PAIRED[0], bottom / FIGSIZE_PAIRED[1],
                           width / FIGSIZE_PAIRED[0], height / FIGSIZE_PAIRED[1]])
        # Boxes: median / IQR; whiskers = full range; no box outline (final style).
        for i, (_, v, col) in enumerate(groups):
            bp = ax.boxplot(
                [v],
                positions=[i],
                widths=0.50,
                capwidths=0.25,
                whis=(0, 100),
                showfliers=False,
                patch_artist=True,
                zorder=2,
                boxprops=dict(facecolor=to_rgba(col, 0.25), edgecolor="none"),
                medianprops=dict(color=col, linewidth=1.6, solid_capstyle="butt"),
                whiskerprops=dict(color=col, linewidth=1.0, solid_capstyle="butt"),
                capprops=dict(color=col, linewidth=1.1, solid_capstyle="butt"),
            )
            for key in ("boxes", "whiskers", "caps"):
                for art in bp[key]:
                    art.set_zorder(2)
            for art in bp["medians"]:
                art.set_zorder(3)

        # Same-islet paired lines (independent fixed jitter on each end, seed 7).
        rng = np.random.default_rng(7)
        jit_pre = rng.uniform(-0.06, 0.06, size=len(before))
        jit_post = rng.uniform(-0.06, 0.06, size=len(before))
        x_pre = 0.0 + jit_pre
        x_post = 1.0 + jit_post
        for xa, xb, a, b in zip(x_pre, x_post, before, after):
            ax.plot([xa, xb], [a, b], color=CONNECTOR, lw=0.7, alpha=0.80,
                    zorder=1, solid_capstyle="round")

        # Individual islets: open circles, coloured edge, white face.
        for xj, v, col in ((x_pre, before, BLUE), (x_post, after, RED)):
            ax.scatter(xj, v, s=30, facecolor="white", edgecolor=col,
                       linewidth=1.1, zorder=5)

        # Final-style group-median labels above each group's maximum.
        for i, (_, v, _) in enumerate(groups):
            ax.text(i, float(np.max(v)) + VALUE_LABEL_GAP,
                    vals["displayed_median_labels"][i],
                    ha="center", va="bottom", fontsize=16, color=TEXT, zorder=6)

        # Final-style bracket and p annotation (exact P/t/df in README/report).
        add_bracket(ax, 0.0, 1.0, BRACKET_Y, BRACKET_LEG, vals["annotation_p"],
                    P_TEXT_Y, fontsize=16)

        ax.set_xlim(*PAIRED_XLIM)
        ax.set_ylim(*PAIRED_YLIM)
        ax.set_xticks([0.0, 1.0])
        ax.set_xticklabels(["before ablation", "after ablation"])
        ax.set_yticks(PAIRED_YTICKS)
        ax.set_yticklabels(PAIRED_YTICKLABELS)
        ax.set_ylabel("Fraction of waves")
        ax.set_title(title, fontsize=20, pad=37)
        for s in ["top", "right"]:
            ax.spines[s].set_visible(False)
        ax.tick_params(direction="out", pad=4)
        ax.tick_params(axis="x", pad=7)

        meta = {
            "figsize_in": list(FIGSIZE_PAIRED),
            "title": title,
            "xlabel": None,
            "ylabel": "Fraction of waves",
            "yticks": PAIRED_YTICKLABELS,
            "median_annotations": vals["displayed_median_labels"],
            "bracket": vals["annotation_p"],
            "exact_p_value": vals["p_value"],
            "exact_t": vals["paired_t"],
            "df": vals["df"],
            "n": vals["n"],
            "n_down": vals["n_down"],
            "n_up": vals["n_up"],
            "annotation_style": (
                "final-like: paired lines + open points; boxes = median/IQR, "
                "whiskers = full range; group medians labelled above each group's "
                "maximum; bracket and p annotation mirrored from the final panel"
            ),
            "box_statistics": vals["box_statistics"],
        }
        files = save_panel(fig, stem, meta)
    return {"files": files, "values": vals, "meta": meta}


def render_fig3c(vals: dict) -> dict:
    return _render_paired_panel(vals, "Fig3C", "Targeted \u03b4-associated WI occupancy")


def render_fig3d(vals: dict) -> dict:
    return _render_paired_panel(vals, "Fig3D", "Strongest pre-existing WI occupancy")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main() -> int:
    print("=" * 78)
    print("Figure 3 single-panel render (3B, 3C, 3D)")
    print(f"Figure_3 root : {FIG_ROOT}")
    print(f"Output dir    : {PANELS}")
    print(f"Python {platform.python_version()} | matplotlib {matplotlib.__version__} | "
          f"numpy {np.__version__} | pandas {pd.__version__} | scipy {scipy.__version__}")
    print("=" * 78)

    inputs = [
        B_SITES_CSV, B_GROUPED_CSV, B_SUMMARY_CSV,
        C_ISLETS_CSV, C_TESTS_CSV,
        D_ISLETS_CSV, D_TESTS_CSV, D_CLOSURE_CSV,
        SUMMARY_PLOT_CSV, COMPOSITION_CSV,
    ]
    before_hash = {p: sha256_file(p) for p in inputs}

    vals_b = load_fig3b()
    vals_c = load_fig3c()
    vals_d = load_fig3d()

    print("\n[Fig3B] representative islet Islet_1_1 initiation-region occupancy")
    print(f"  waves: before {vals_b['n_before']} | after {vals_b['n_after']}")
    print("  before (%):", vals_b["before_pct"])
    print("  after  (%):", vals_b["after_pct"])
    print("  grouped before/after:",
          {k: (round(v["before"], 4), round(v["after"], 4)) for k, v in vals_b["grouped"].items()})
    print(f"  entropy: {vals_b['entropy_before']:.4f} -> {vals_b['entropy_after']:.4f}")

    print("\n[Fig3C] targeted delta-associated WI occupancy (18-islet cohort)")
    print(f"  n = {vals_c['n']} | medians {vals_c['median_labels']} "
          f"(displayed {vals_c['displayed_median_labels']})")
    print(f"  means: before {vals_c['mean_before_pct']:.2f}% | after {vals_c['mean_after_pct']:.2f}% | "
          f"mean change {vals_c['mean_change_pct']:+.2f}% "
          f"(95% CI {vals_c['ci95_change_pct']})")
    print(f"  two-sided paired t = {vals_c['paired_t']:.6f}, df = {vals_c['df']}, "
          f"P = {vals_c['p_value']:.6e} | dz = {vals_c['cohen_dz']:.4f} | "
          f"{vals_c['n_down']}/{vals_c['n']} down | Wilcoxon P = {vals_c['wilcoxon_p']:.6e}")
    print(f"  panel annotation: {vals_c['annotation_p']}")

    print("\n[Fig3D] strongest pre-existing competitor occupancy (15 competitor islets)")
    print(f"  n = {vals_d['n']} | medians {vals_d['median_labels']} "
          f"(displayed {vals_d['displayed_median_labels']})")
    print(f"  means: before {vals_d['mean_before_pct']:.2f}% | after {vals_d['mean_after_pct']:.2f}% | "
          f"mean change {vals_d['mean_change_pct']:+.2f}% "
          f"(95% CI {vals_d['ci95_change_pct']})")
    print(f"  two-sided paired t = {vals_d['paired_t']:.6f}, df = {vals_d['df']}, "
          f"P = {vals_d['p_value']:.6e} | dz = {vals_d['cohen_dz']:.4f} | "
          f"{vals_d['n_up']}/{vals_d['n']} up | Wilcoxon P = {vals_d['wilcoxon_p']:.6e}")
    print(f"  panel annotation: {vals_d['annotation_p']}")
    cl = vals_d["closure_consistency"]
    print(f"  closure check (note only, not drawn): observed {cl['observed_mean_after']:.4f} vs "
          f"expected {cl['closure_expected_mean_after']:.4f}; difference {cl['observed_minus_closure']:+.4f} "
          f"(95% CI {cl['ci95_low']:+.4f} to {cl['ci95_high']:+.4f}); paired-t P = {cl['paired_p']:.4f}")
    print(f"  post-ablation new-site share: {vals_d['new_site_share_after'] * 100:.1f}% "
          f"({vals_d['new_site_share_after_competitor15'] * 100:.1f}% within the 15 competitor islets)")

    results = {
        "Fig3B": render_fig3b(vals_b),
        "Fig3C": render_fig3c(vals_c),
        "Fig3D": render_fig3d(vals_d),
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
            print(f"  {f['path']:14s} {f['bytes']:>8d} bytes{extra}  sha256={f['sha256'][:16]}...")

    # Inputs must be untouched by the render.
    after_hash = {p: sha256_file(p) for p in inputs}
    assert after_hash == before_hash, "an input table changed during rendering"

    print("Done.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
