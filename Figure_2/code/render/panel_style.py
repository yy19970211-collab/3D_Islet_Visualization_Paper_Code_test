"""Shared Arial styling, colours and annotation helpers for the Figure 2 / S3-S5
single-panel rendered figures (final 2026-12-31 tables; rendered 2026-12-31).

Design references
-----------------
* ``Figure_2/code/2C_manual_origin/plot_per_islet_origin_boxplot_all40.py``
  and ``analyze_exact_origin_categories.py`` (box/point/bracket conventions,
  colour semantics, 9 x 5.625 in canvas).
* ``Figure_2/data/2D/analysis/fig2_radial_analysis.py`` (K-score colours,
  box-whisker + paired-line style, k = 1-10 layout).
* The final panels in ``Final_Figure/`` (panel titles, coloured title words,
  bracket placement, median-label style).

Only the render scripts import this module; nothing here reads or writes data
tables. All source tables are read-only in the render scripts.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.offsetbox import AnchoredOffsetbox, HPacker, TextArea

# --------------------------------------------------------------------------- #
# Colours (taken from the original plotting scripts / sampled from final maps)
# --------------------------------------------------------------------------- #
INK = "#222222"
COLORS = {
    "delta": "#DC2615",       # delta / deltaCs  (original 2C + 2D scripts)
    "fac": "#1C3D96",         # FAC / FRC        (original 2C + 2D scripts)
    "alpha": "#1B993A",       # alpha / alphaCs  (original 2D script)
    "both": "#6A3D9A",        # Both             (original S5 script)
    "neither": "#808080",     # neither / ndnF   (original 2C + S5 scripts)
    "orange": "#F5A04A",
    "orange_edge": "#D97706",
    "s3_red": "#E95554",      # S3B red box fill   (sampled from final S3B)
    "s3_grey": "#AAA9A9",     # S3B grey box fill  (sampled from final S3B)
    "s3_grey_dark": "#6F6F6F",
    "pink": "#F2A0A0",        # S4D k = 5 dashed highlight (final figure)
}


# --------------------------------------------------------------------------- #
# Global style
# --------------------------------------------------------------------------- #
def apply_style(font_size=11.0, axes_labelsize=12.0, xtick_labelsize=11.5,
                ytick_labelsize=11.5, axes_linewidth=0.9):
    """Set the Arial / vector-font rcParams shared by all rendered panels."""
    plt.rcParams.update({
        "font.family": "Arial",
        "font.size": font_size,
        "axes.labelsize": axes_labelsize,
        "xtick.labelsize": xtick_labelsize,
        "ytick.labelsize": ytick_labelsize,
        "axes.linewidth": axes_linewidth,
        "axes.edgecolor": INK,
        "axes.labelcolor": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "text.color": INK,
        "pdf.fonttype": 42,          # embed TrueType (editable text)
        "ps.fonttype": 42,
        "svg.fonttype": "none",      # keep editable text in SVG
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
    })


# --------------------------------------------------------------------------- #
# Text / bracket helpers
# --------------------------------------------------------------------------- #
def add_colored_text(ax, parts, *, x=0.5, y=1.10, fontsize=15, sep=0, zorder=10):
    """Anchor a centred run of differently coloured text above an axes.

    ``parts`` is an iterable of ``(text, colour, weight)`` tuples; spaces are
    preserved inside the text pieces.  Coordinates are axes fractions.
    """
    areas = [
        TextArea(t, textprops=dict(color=c, fontsize=fontsize, fontweight=w,
                                   fontfamily="Arial"))
        for t, c, w in parts
    ]
    packer = HPacker(children=areas, align="baseline", pad=0, sep=sep)
    box = AnchoredOffsetbox(
        loc="center", child=packer, bbox_to_anchor=(x, y),
        bbox_transform=ax.transAxes, frameon=False, borderpad=0, pad=0,
        zorder=zorder,
    )
    ax.add_artist(box)
    return box


def add_plain_text(ax, text, *, x=0.5, y=1.04, fontsize=10.5, color="#555555",
                   style="normal", weight="normal", ha="center", va="center",
                   zorder=10):
    """Plain text in axes-fraction coordinates (not clipped)."""
    return ax.text(x, y, text, transform=ax.transAxes, ha=ha, va=va,
                   fontsize=fontsize, color=color, fontstyle=style,
                   fontweight=weight, zorder=zorder, clip_on=False)


def bracket(ax, x1, x2, y, h, text="", lw=1.0, fontsize=10, color=INK,
            text_offset=0.8, zorder=6):
    """Square bracket: horizontal at y + h, short legs down to y, label above."""
    ax.plot([x1, x1, x2, x2], [y, y + h, y + h, y], color=color, lw=lw,
            clip_on=False, zorder=zorder, solid_capstyle="butt")
    if text:
        ax.text((x1 + x2) / 2, y + h + text_offset, text, ha="center",
                va="bottom", fontsize=fontsize, color=color, zorder=zorder,
                clip_on=False)


# --------------------------------------------------------------------------- #
# P-value formatting (final-figure style; exact values live in the READMEs)
# --------------------------------------------------------------------------- #
def fmt_p_2sig(p):
    """Fig2D / S4D final style: 2 significant figures, scientific below 1e-3."""
    if p < 1e-3:
        return f"p = {p:.1e}"
    return f"p = {p:.3f}"


def fmt_p_s5(p):
    """S5 final style: scientific below 1e-3, 4 dp for 1e-3..1e-2, else 3 s.f."""
    if p < 1e-3:
        return f"p = {p:.1e}"
    if p < 0.01:
        return f"p = {p:.4f}"
    suffix = " (n.s.)" if p >= 0.05 else ""
    return f"p = {p:.3g}{suffix}"


# --------------------------------------------------------------------------- #
# Output
# --------------------------------------------------------------------------- #
def save_panel(fig, outdir, stem, *, title=None, png_dpi=300):
    """Write ``<stem>.pdf``, ``<stem>.png`` (300 dpi) and ``<stem>.svg``.

    The figure canvas is written as-is (no tight-bbox cropping) so the nominal
    dimensions from the original scripts are preserved.  All panels are laid
    out with explicit margins so nothing is clipped.
    """
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    written = {}
    pdf_meta = {"Title": title} if title else None
    pdf_path = outdir / f"{stem}.pdf"
    fig.savefig(pdf_path, format="pdf", facecolor="white", metadata=pdf_meta)
    written["pdf"] = pdf_path
    png_path = outdir / f"{stem}.png"
    fig.savefig(png_path, format="png", dpi=png_dpi, facecolor="white")
    written["png"] = png_path
    if title:
        svg_meta = {"Title": title}
    else:
        svg_meta = None
    svg_path = outdir / f"{stem}.svg"
    fig.savefig(svg_path, format="svg", facecolor="white", metadata=svg_meta)
    written["svg"] = svg_path
    plt.close(fig)
    return written
