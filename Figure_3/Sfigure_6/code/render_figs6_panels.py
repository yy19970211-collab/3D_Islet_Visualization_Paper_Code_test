"""Render the Figure S6B statistical panel (normalised calcium traces).

Reads ``Sfigure_6/results/tables/`` and the raw ROI tables, re-derives the
min-max normalisation from the raw series as a cross-check, and writes:

    results/panels/FigS6B/FigS6B.pdf / .png (300 dpi) / .svg

Traces are stacked delta +0 (red, bottom), beta_1 +1 (blue, middle),
beta_2 +2 (blue, top); values are min-max normalised jointly over all three ROI
columns per phase, full raw series, first 1800 frames plotted.  Panel letter
"B" is not embedded.  The plotting logic and styling are unchanged from the
reference renderer; only paths and output locations were adapted.

Run from anywhere:
    python Figure_3/Sfigure_6/code/render_figs6_panels.py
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
from matplotlib.ticker import MultipleLocator

FIG_ROOT = Path(__file__).resolve().parents[2]  # .../Figure_3
S6 = FIG_ROOT / "Sfigure_6"
PANELS = S6 / "results" / "panels"
TABLES = S6 / "results" / "tables"

TRACE_CSV = TABLES / "S6B_calcium_traces_normalized.csv"
SUMMARY_CSV = TABLES / "S6B_calcium_trace_summary.csv"
DYNAMICS_CSV = TABLES / "S6B_ablation_dynamics_summary.csv"
RAW_BEFORE_CSV = S6 / "data" / "S5" / "data" / "calcium dynamics" / "Results_before.csv"
RAW_AFTER_CSV = S6 / "data" / "S5" / "data" / "calcium dynamics" / "Results_after.csv"

# ---------------------------------------------------------------------------
# Panel style: colours and fonts follow the reference FigS6B panel.
# ---------------------------------------------------------------------------
TRACE_BLUE = "#8AC4DE"     # beta traces (final raster)
TRACE_RED = "#EB6A8A"      # delta trace (final raster)
LABEL_BLUE = "#59A1DD"     # "beta Cell" right-hand labels (final raster)
LABEL_RED = "#F257A8"      # "delta Cell" right-hand label (final raster)
TEXT = "#000000"
GRID = "#6F6F6F"

PNG_DPI = 300
FIGSIZE = (5.90, 7.35)

# Axes geometry in inches inside the 5.90 x 7.35 in figure.
AX_LEFT = 0.82
AX_WIDTH = 4.30
AX_HEIGHT = 2.63
AX_BOTTOM_LOWER = 0.70
AX_BOTTOM_UPPER = 4.34
# Final panel y/x ranges.  The final PDF uses a compressed 0-2.6 display; the
# canonical +0/+1/+2 stacking needs 0-3.0 for the beta_2 trace, so the axis is
# extended to 3.0 and labelled 0.0-3.0 (final-like ticks/grid at integer/half steps).
YLIM = (-0.12, 3.18)
YTICKS = [0.0, 1.0, 2.0, 3.0]
YTICKLABELS = ["0.0", "1.0", "2.0", "3.0"]
XLIM = (0.0, 1800.0)
XTICKS = [0, 500, 1000, 1500]

# Canonical archived stacking: series -> (offset, trace colour, label, label colour).
ROIS_ORDER = ["delta", "beta_1", "beta_2"]
STACK = [
    ("delta", 0.0, TRACE_RED, "\u03b4 Cell", LABEL_RED),
    ("beta_1", 1.0, TRACE_BLUE, "\u03b2 Cell 1", LABEL_BLUE),
    ("beta_2", 2.0, TRACE_BLUE, "\u03b2 Cell 2", LABEL_BLUE),
]
# Display order for legend-free right-hand labels: top (beta_2) to bottom (delta).
LABEL_ORDER = ["beta_2", "beta_1", "delta"]

BASE_RC = {
    "font.family": "Arial",
    "font.size": 9.5,
    "axes.labelsize": 10,
    "axes.titlesize": 14,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "axes.linewidth": 0.9,
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
    "xtick.minor.width": 0.6,
    "ytick.minor.width": 0.6,
    "xtick.major.size": 5.0,
    "ytick.major.size": 5.0,
    "xtick.minor.size": 2.5,
    "ytick.minor.size": 2.5,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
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


# ---------------------------------------------------------------------------
# Values: load final tables and verify them before plotting
# ---------------------------------------------------------------------------
def load_s6b() -> dict:
    """S6B normalised calcium traces, canonical archived stacking (+0/+1/+2)."""
    tr = pd.read_csv(TRACE_CSV)
    summary = pd.read_csv(SUMMARY_CSV)
    dynamics = pd.read_csv(DYNAMICS_CSV)

    assert tr.shape == (1800, 8), tr.shape
    assert tr["frame"].astype(int).tolist() == list(range(1, 1801))
    assert tr["time_sec"].astype(float).tolist() == [float(v) for v in range(1, 1801)]

    # Reconstruct the normalised table from the raw full-series ROI traces
    # (min-max over the full raw series; first 1800 frames plotted).  This must
    # reproduce the canonical result table exactly.
    raw_before = pd.read_csv(RAW_BEFORE_CSV)
    raw_after = pd.read_csv(RAW_AFTER_CSV)
    assert raw_before.shape == (2100, 4), raw_before.shape
    assert raw_after.shape == (1800, 4), raw_after.shape
    assert raw_before.columns.tolist() == [" ", "delta", "beta 1", "beta 2"]
    assert raw_after.columns.tolist() == [" ", "delta", "beta_1", "beta_2"]
    raw_map = {
        "before": (raw_before, {"delta": "delta", "beta_1": "beta 1", "beta_2": "beta 2"}),
        "after": (raw_after, {"delta": "delta", "beta_1": "beta_1", "beta_2": "beta_2"}),
    }

    phases = {}
    for phase in ("before", "after"):
        raw, colmap = raw_map[phase]
        raw_mat = np.column_stack([raw[colmap[r]].to_numpy(float) for r in ROIS_ORDER])
        raw_lo, raw_hi = float(raw_mat.min()), float(raw_mat.max())
        norm_mat = (raw_mat - raw_lo) / (raw_hi - raw_lo)
        all_tabs = []
        phase_vals = {}
        for idx, (roi, _offset, _col, _lab, _lcol) in enumerate(STACK):
            raw_x = raw[colmap[roi]].to_numpy(float)
            raw_min, raw_max = float(raw_x.min()), float(raw_x.max())
            raw_mean = float(raw_x.mean())
            norm = norm_mat[:, idx]
            tab = tr[f"{phase}_{roi}"].to_numpy(float)
            assert np.allclose(norm[:1800], tab, atol=1e-12, rtol=0), f"{phase} {roi}: normalisation mismatch"
            all_tabs.append(tab)
            phase_vals[roi] = {
                "raw_min_full": raw_min,
                "raw_max_full": raw_max,
                "raw_range_full": raw_max - raw_min,
                "raw_mean_full": raw_mean,
                "n_frames_raw": int(len(raw_x)),
                "n_frames_plotted": 1800,
                "normalized_mean_plotted": float(tab.mean()),
                "normalized_sd_plotted": float(tab.std(ddof=1)),
                "normalized_min_plotted": float(tab.min()),
                "normalized_max_plotted": float(tab.max()),
            }
            # Cross-check the curated trace summary table.
            srow = summary[(summary["phase"] == phase) & (summary["roi"] == roi)]
            assert len(srow) == 1, (phase, roi)
            srow = srow.iloc[0]
            assert int(srow["n_frames_total"]) == int(len(raw_x))
            assert int(srow["n_frames_plotted"]) == 1800
            for key, tol in [
                ("raw_min_full", 1e-9), ("raw_max_full", 1e-9),
                ("raw_range_full", 1e-9), ("raw_mean_full", 1e-9),
                ("normalized_mean_plotted", 1e-9),
                ("normalized_sd_plotted", 1e-9),
                ("normalized_min_plotted", 1e-12),
                ("normalized_max_plotted", 1e-12),
            ]:
                assert abs(float(srow[key]) - phase_vals[roi][key]) < tol, (phase, roi, key)
        phases[phase] = phase_vals

    # Cross-check the before/after ratio table.
    dmap = {("raw_range_full", "delta"): 0.33989799921537855,
            ("raw_range_full", "beta_1"): 0.878041640117791,
            ("raw_range_full", "beta_2"): 0.685121107266436,
            ("raw_mean_full", "delta"): 0.5412712877382521,
            ("raw_mean_full", "beta_1"): 0.8911575850047501,
            ("raw_mean_full", "beta_2"): 0.8560438053130638,
            ("normalized_sd_plotted", "delta"): 0.5902709424057588,
            ("normalized_sd_plotted", "beta_1"): 1.7159327732002996,
            ("normalized_sd_plotted", "beta_2"): 1.4515779690590411}
    for (metric, roi), expected in dmap.items():
        row = dynamics[(dynamics["metric"] == metric) & (dynamics["roi"] == roi)]
        assert len(row) == 1, (metric, roi)
        before_v = phases["before"][roi][metric]
        after_v = phases["after"][roi][metric]
        assert abs(float(row["after"].iloc[0]) - after_v) < 1e-9
        assert abs(float(row["before"].iloc[0]) - before_v) < 1e-9
        assert abs(float(row["after_to_before_ratio"].iloc[0]) - expected) < 1e-9

    # Series stacking description used by the plot (offset in y units).
    series = []
    for roi, offset, col, lab, lcol in STACK:
        series.append({
            "roi": roi,
            "offset": offset,
            "trace_color": col,
            "label": lab,
            "label_color": lcol,
            "display_y_before_min": phases["before"][roi]["normalized_min_plotted"] + offset,
            "display_y_before_max": phases["before"][roi]["normalized_max_plotted"] + offset,
            "display_y_after_min": phases["after"][roi]["normalized_min_plotted"] + offset,
            "display_y_after_max": phases["after"][roi]["normalized_max_plotted"] + offset,
        })

    return {
        "n_recordings": 1,
        "n_frames_plotted": 1800,
        "x_units": "time_sec (frame index 1-1800 = time 1-1800 s; 1 frame = 1 s)",
        "offsets": {"delta": 0.0, "beta_1": 1.0, "beta_2": 2.0},
        "stacking_order_bottom_to_top": ["delta (+0)", "beta_1 (+1)", "beta_2 (+2)"],
        "series": series,
        "before": phases["before"],
        "after": phases["after"],
        "total_frames_raw": {"before": 2100, "after": 1800},
        "normalization": "global per phase across all 3 ROI columns (min-max over full raw series); first 1800 frames plotted",
        "label_discrepancy": {
            "canonical_archived_stacking": "delta +0 (bottom), beta_1 +1 (middle), beta_2 +2 (upper)",
            "final_pdf_labels": "upper blue = 'beta Cell 1', middle blue = 'beta Cell 2' (swapped relative to archived stacking)",
            "final_pdf_display_span": "approx 0-2.6 (upper blue trace spans ~2.09-2.50); archived/canonical span is 0-3.0 with ylim -0.15..3.15",
            "this_render": "canonical archived stacking/values; each trace labelled for the series actually drawn (upper = beta_2 -> 'beta Cell 2'; middle = beta_1 -> 'beta Cell 1')",
            "author_action": "verify beta-cell ROI numbering in the source recording; the result-table values are unchanged either way. The final figure's labels and display scale cannot both be reproduced from the archived canonical mapping.",
        },
    }


# ---------------------------------------------------------------------------
# Plotting
# ---------------------------------------------------------------------------
def render_s6b(vals: dict) -> dict:
    """FigS6B - normalised calcium traces before and after ablation (two rows)."""
    tr = pd.read_csv(TRACE_CSV)
    x = tr["time_sec"].to_numpy(float)

    with plt.rc_context(BASE_RC):
        fig = plt.figure(figsize=FIGSIZE)
        ax_top = fig.add_axes([AX_LEFT / FIGSIZE[0], AX_BOTTOM_UPPER / FIGSIZE[1],
                               AX_WIDTH / FIGSIZE[0], AX_HEIGHT / FIGSIZE[1]])
        ax_bot = fig.add_axes([AX_LEFT / FIGSIZE[0], AX_BOTTOM_LOWER / FIGSIZE[1],
                               AX_WIDTH / FIGSIZE[0], AX_HEIGHT / FIGSIZE[1]], sharex=ax_top)

        for ax, phase, title in [(ax_top, "before", "Before Ablation"),
                                 (ax_bot, "after", "After Ablation")]:
            # Grid first (behind traces): horizontal every 0.5, vertical at 500/1000/1500.
            for yv in np.arange(0.5, 3.01, 0.5):
                ax.axhline(yv, color=GRID, lw=0.7, ls=(0, (4, 3)), zorder=0)
            for xv in (500.0, 1000.0, 1500.0):
                ax.axvline(xv, color=GRID, lw=0.7, ls=(0, (4, 3)), zorder=0)

            # Traces in canonical stacking; draw delta, beta_1, beta_2.
            label_y = {}
            for roi, offset, col, lab, lcol in STACK:
                y = tr[f"{phase}_{roi}"].to_numpy(float) + offset
                ax.plot(x, y, color=col, lw=1.1, zorder=3, solid_capstyle="round")
                label_y[roi] = (float(y.min()) + float(y.max())) / 2.0

            # Right-hand coloured series labels (final style), at the vertical
            # mid-point of each trace's plotted range.  Labels follow the series
            # actually drawn (canonical archived mapping; see module docstring).
            for roi in LABEL_ORDER:
                _roi, _off, _col, lab, lcol = [s for s in STACK if s[0] == roi][0]
                ax.text(1838.0, label_y[roi], lab, ha="left", va="center",
                        fontsize=10, color=lcol, clip_on=False, zorder=5)

            ax.set_xlim(*XLIM)
            ax.set_ylim(*YLIM)
            ax.set_yticks(YTICKS)
            ax.set_yticklabels(YTICKLABELS)
            ax.yaxis.set_minor_locator(MultipleLocator(0.1))
            ax.xaxis.set_minor_locator(MultipleLocator(100))
            ax.set_xticks(XTICKS)
            ax.set_ylabel("Normalized Intensity", fontsize=10, labelpad=4)
            ax.set_title(title, fontsize=14, pad=10)
            ax.tick_params(which="major", direction="in", length=5.0, width=0.8,
                           top=True, right=True, labelsize=9)
            ax.tick_params(which="minor", direction="in", length=2.5, width=0.6,
                           top=True, right=True)
            for sp in ax.spines.values():
                sp.set_linewidth(0.9)
                sp.set_color(TEXT)
            if phase == "before":
                ax.tick_params(axis="x", labelbottom=False)
            else:
                ax.set_xlabel("Time (sec)", fontsize=9.5, labelpad=3)

        meta = {
            "figsize_in": list(FIGSIZE),
            "titles": ["Before Ablation", "After Ablation"],
            "xlabel": "Time (sec)",
            "ylabel": "Normalized Intensity",
            "xticks_sec": XTICKS,
            "yticks": YTICKLABELS,
            "trace_colors": {"beta": TRACE_BLUE, "delta": TRACE_RED},
            "right_label_colors": {"beta": LABEL_BLUE, "delta": LABEL_RED},
            "offsets": {"delta": 0.0, "beta_1": 1.0, "beta_2": 2.0},
            "right_labels_top_to_bottom": ["\u03b2 Cell 2", "\u03b2 Cell 1", "\u03b4 Cell"],
            "annotation_style": (
                "final-like: two stacked trace rows; full box axes with inward major/minor "
                "ticks; dashed grid at 0.5 intensity steps and 500-frame steps; coloured "
                "right-hand series labels; titles 'Before Ablation'/'After Ablation'. "
                "Canonical +0/+1/+2 stacking forces a 0-3.15 y axis (final PDF compresses to ~0-2.6)."
            ),
            "label_note": (
                "Traces labelled for the series actually drawn under the canonical archived "
                "stacking (upper = beta_2 -> 'beta Cell 2'; middle = beta_1 -> 'beta Cell 1'). "
                "The final PDF shows the two beta labels swapped; see README/report."
            ),
            "no_inferential_test": True,
        }
        files = save_panel(fig, "FigS6B", meta)
    return {"files": files, "values": vals, "meta": meta}


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main() -> int:
    print("=" * 78)
    print("Figure S6B single-panel render (calcium traces)")
    print(f"Figure_3 root : {FIG_ROOT}")
    print(f"Output dir    : {PANELS}")
    print(f"Python {platform.python_version()} | matplotlib {matplotlib.__version__} | "
          f"numpy {np.__version__} | pandas {pd.__version__} | scipy {scipy.__version__}")
    print("=" * 78)

    inputs = [TRACE_CSV, SUMMARY_CSV, DYNAMICS_CSV, RAW_BEFORE_CSV, RAW_AFTER_CSV]
    before_hash = {p: sha256_file(p) for p in inputs}

    vals = load_s6b()

    print("\n[FigS6B] normalised calcium traces (n = 1 representative recording)")
    print("  frames plotted: 1800 (raw: before 2100, after 1800)")
    print("  canonical stacking (bottom->top):", vals["stacking_order_bottom_to_top"])
    for phase in ("before", "after"):
        print(f"  {phase}:")
        for roi, _off, _col, lab, _lcol in STACK:
            v = vals[phase][roi]
            print(f"    {roi:7s} raw min/max/mean = {v['raw_min_full']:.3f}/{v['raw_max_full']:.3f}/"
                  f"{v['raw_mean_full']:.3f} | normalised mean={v['normalized_mean_plotted']:.4f} "
                  f"sd={v['normalized_sd_plotted']:.4f}")
    res = render_s6b(vals)

    print("\nFiles written:")
    for ext in ("pdf", "png", "svg"):
        f = res["files"][ext]
        extra = ""
        if ext == "png":
            extra = f" ({f['width_px']}x{f['height_px']} px @ {f['dpi']} dpi)"
        elif ext == "pdf":
            extra = f" (pages={f['pages']})"
        print(f"  {f['path']:14s} {f['bytes']:>8d} bytes{extra}  sha256={f['sha256'][:16]}...")

    after_hash = {p: sha256_file(p) for p in inputs}
    assert after_hash == before_hash, "an input table changed during rendering"

    print("Done.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
