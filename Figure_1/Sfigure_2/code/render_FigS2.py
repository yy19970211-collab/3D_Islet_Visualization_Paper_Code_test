"""Render the Figure S2 single panel: per-islet initiation-region occupancy bars.

The plotting logic follows the original Figure S2 script: 7 x 6 grid, 40 panels
(2 blank slots), teal bars, y = fraction of waves (0-1), panel titles
"Batch · mouse-islet", "Fraction of waves" on the leftmost column only, Arial
6.5-7 pt.  Data are read from the shared manual-label table and the
``Sfigure_2/results/tables/`` tables and written to:

    Sfigure_2/results/panels/FigS2/FigS2.pdf / .png (300 dpi) / .svg

Run from the package root or from Figure_1/:
    python Figure_1/Sfigure_2/code/render_FigS2.py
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

HERE = Path(__file__).resolve().parent
SFIG_ROOT = HERE.parent      # .../Figure_1/Sfigure_2
FIG_ROOT = SFIG_ROOT.parent   # .../Figure_1
PKG_ROOT = FIG_ROOT.parent
TABLES_DIR = SFIG_ROOT / "results" / "tables"
OUT_DIR = SFIG_ROOT / "results" / "panels" / "FigS2"

INPUT_CSV = PKG_ROOT / "manual_labels" / "derived" / "FigS1C_WIS_frequencies.csv"
CANON_CSV = TABLES_DIR / "S2_per_islet_WIS_bars.csv"
PANEL_ORDER_CSV = TABLES_DIR / "S2_panel_order.csv"
PER_ISLET_STATS_CSV = TABLES_DIR / "S2_per_islet_summary_stats.csv"
COHORT_STATS_CSV = TABLES_DIR / "S2_cohort_summary_stats.csv"
VALIDATION_CSV = TABLES_DIR / "S2_validation_checks.csv"
PAIRED_CSV = FIG_ROOT / "results" / "tables" / "Fig1E_equal_occupancy_null.csv"

TEAL = "#3F7C85"
TEXT = "#222222"
NROWS, NCOLS = 7, 6
FIGSIZE = (8.0, 8.0)
PNG_DPI = 300

RC = {
    "font.family": "Arial",
    "font.size": 7,
    "axes.labelsize": 7,
    "xtick.labelsize": 6.5,
    "ytick.labelsize": 6.5,
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.major.size": 2.0,
    "ytick.major.size": 2.0,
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
# Utilities
# ---------------------------------------------------------------------------
def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def png_size(path: Path) -> tuple[int, int]:
    with open(path, "rb") as fh:
        head = fh.read(24)
    if head[:8] != b"\x89PNG\r\n\x1a\n":
        raise ValueError(f"not a PNG: {path}")
    width, height = struct.unpack(">II", head[16:24])
    return int(width), int(height)


# ---------------------------------------------------------------------------
# Load and validate final S2 panel data
# ---------------------------------------------------------------------------
def load_and_validate() -> dict:
    df = pd.read_csv(INPUT_CSV)
    canon = pd.read_csv(CANON_CSV)

    # Canonical site-level input and its copy under result/ must agree exactly.
    assert sha256_file(INPUT_CSV) == sha256_file(CANON_CSV), "S2 canonical copy differs from source CSV"
    assert df.equals(canon), "S2 canonical copy differs from source CSV content"

    required = ["batch", "mouse", "islet", "site", "firing_frequency", "n_classifiable_waves"]
    assert list(df.columns) == required, list(df.columns)
    assert len(df) == 185, len(df)

    groups = list(df.groupby(["batch", "mouse", "islet"], sort=False))
    assert len(groups) == 40, len(groups)

    # Cross-check panel order table (1-40, row-major 7 x 6).
    order = pd.read_csv(PANEL_ORDER_CSV)
    assert len(order) == 40
    assert order["panel_index"].astype(int).tolist() == list(range(1, 41))
    assert order["batch"].tolist() == [g[0][0] for g in groups]
    assert order["islet"].tolist() == [g[0][2] for g in groups]
    assert order["mouse"].astype(int).tolist() == [int(g[0][1]) for g in groups]

    # Cross-check against the 40-islet 1D/1E input (K_active_sites, N_waves, observed_pdom).
    # Note: islet IDs such as M1-I1 occur in both batches, so key by (batch, instance).
    paired = pd.read_csv(PAIRED_CSV).set_index(["batch", "instance"])

    panel_info = []
    for idx, (key, g) in enumerate(groups, start=1):
        batch, mouse, islet = key
        g = g.sort_values("site")
        sites = g["site"].astype(int).to_numpy()
        freq = g["firing_frequency"].to_numpy(float)
        waves = int(g["n_classifiable_waves"].iloc[0])
        assert g["n_classifiable_waves"].nunique() == 1
        assert np.isfinite(freq).all() and (freq >= 0).all() and (freq <= 1).all()
        assert abs(freq.sum() - 1.0) < 1e-9, (islet, freq.sum())
        active = int((freq > 0).sum())
        dominant_idx = int(np.argmax(freq))
        dominant_site = int(sites[dominant_idx])
        dominant_freq = float(freq[dominant_idx])

        row = paired.loc[(str(batch), str(islet))]
        assert int(row["K_active_sites"]) == active, (islet, active, int(row["K_active_sites"]))
        assert int(row["N_waves"]) == waves, (islet, waves, int(row["N_waves"]))
        assert abs(float(row["observed_pdom"]) - dominant_freq) < 1e-12, (islet, dominant_freq, row["observed_pdom"])

        panel_info.append(
            {
                "panel_index": idx,
                "batch": str(batch),
                "mouse": int(mouse),
                "islet": str(islet),
                "grid_row": (idx - 1) // NCOLS + 1,
                "grid_col": (idx - 1) % NCOLS + 1,
                "n_sites_shown": int(len(sites)),
                "n_active_sites": active,
                "n_zero_sites": int((freq == 0).sum()),
                "sites": sites.tolist(),
                "firing_frequencies": [round(float(v), 10) for v in freq],
                "n_classifiable_waves": waves,
                "sum_frequency": round(float(freq.sum()), 12),
                "dominant_site": dominant_site,
                "dominant_frequency": round(dominant_freq, 10),
                "dominant_percent": round(dominant_freq * 100.0, 4),
            }
        )

    # Cohort checks.
    assert len(df[df["firing_frequency"] > 0]) == 180
    assert len(df[df["firing_frequency"] == 0]) == 5
    zero_panels = sorted({(r.batch, r.islet) for r in df[df["firing_frequency"] == 0].itertuples()})
    assert len(zero_panels) == 5, zero_panels
    n_b1 = sum(1 for p in panel_info if p["batch"] == "Batch 1")
    n_b2 = sum(1 for p in panel_info if p["batch"] == "Batch 2")
    assert (n_b1, n_b2) == (23, 17), (n_b1, n_b2)
    # Mouse IDs restart per batch (Batch 1: 1-8, Batch 2: 1-6), so count (batch, mouse) pairs.
    assert len({(p["batch"], p["mouse"]) for p in panel_info}) == 14

    dom = np.array([p["dominant_percent"] for p in panel_info])
    assert abs(np.median(dom) - 50.0) < 1e-9, np.median(dom)
    assert abs(dom.mean() - 53.1003) < 1e-3, dom.mean()
    assert int((dom >= 50.0).sum()) == 21

    # Active-site K distribution must equal Figure 1D.
    k_active = pd.Series([p["n_active_sites"] for p in panel_info]).value_counts().sort_index()
    assert k_active.to_dict() == {2: 1, 3: 11, 4: 8, 5: 10, 6: 7, 7: 3}, k_active.to_dict()
    k_shown = pd.Series([p["n_sites_shown"] for p in panel_info]).value_counts().sort_index()
    assert k_shown.to_dict() == {2: 1, 3: 9, 4: 8, 5: 12, 6: 7, 7: 2, 8: 1}, k_shown.to_dict()
    assert sum(p["n_classifiable_waves"] for p in panel_info) == 1572

    # Final GCG M1-I3 panel (Batch 1): 55 classifiable waves, 6 sites, dominant 37.58%.
    m1i3 = next(p for p in panel_info if p["batch"] == "Batch 1" and p["islet"] == "M1-I3")
    assert m1i3["n_classifiable_waves"] == 55, m1i3["n_classifiable_waves"]
    assert m1i3["n_sites_shown"] == 6 and m1i3["n_active_sites"] == 6
    assert m1i3["dominant_site"] == 2
    assert abs(m1i3["dominant_percent"] - 37.5758) < 1e-3, m1i3["dominant_percent"]

    # Cross-check curated cohort summary table.
    cohort = pd.read_csv(COHORT_STATS_CSV).set_index("metric")["value"]
    assert int(float(cohort["n_islets"])) == 40
    assert int(float(cohort["n_site_rows"])) == 185
    assert int(float(cohort["n_active_sites"])) == 180
    assert int(float(cohort["n_zero_sites"])) == 5
    assert abs(float(cohort["dominant_frequency_median_percent"]) - np.median(dom)) < 1e-9
    assert abs(float(cohort["dominant_frequency_mean_percent"]) - dom.mean()) < 1e-3
    assert int(float(cohort["n_islets_dominant_ge_50_percent"])) == 21
    assert str(cohort["matches_Fig1D_K_active"]).strip().lower() == "yes"
    assert str(cohort["matches_Fig1E_observed_pdom"]).strip().lower() == "yes"

    # Cross-check per-islet summary table.
    per_islet = pd.read_csv(PER_ISLET_STATS_CSV)
    assert len(per_islet) == 40
    merged = pd.DataFrame(panel_info).merge(
        per_islet, on=["panel_index", "batch", "mouse", "islet"], suffixes=("_render", "_stats"), validate="one_to_one"
    )
    assert len(merged) == 40
    for col in ["n_sites_shown", "n_active_sites", "n_zero_sites", "n_classifiable_waves", "dominant_site"]:
        assert np.array_equal(merged[f"{col}_render"].to_numpy(int), merged[f"{col}_stats"].to_numpy(int)), col
    assert np.allclose(merged["sum_frequency_render"], merged["sum_frequency_stats"], atol=1e-9)
    assert np.allclose(merged["dominant_percent_render"], merged["dominant_percent_stats"], atol=1e-3)

    # Cross-check validation table (8/8 passed).
    valid = pd.read_csv(VALIDATION_CSV)
    assert len(valid) == 8 and valid["passed"].astype(str).str.lower().eq("true").all(), valid

    return {
        "df": df,
        "groups": groups,
        "panel_info": panel_info,
        "zero_panels": zero_panels,
        "m1i3": m1i3,
        "n_b1": n_b1,
        "n_b2": n_b2,
        "dom_median": float(np.median(dom)),
        "dom_mean": float(dom.mean()),
        "k_active": {int(k): int(v) for k, v in k_active.items()},
        "k_shown": {int(k): int(v) for k, v in k_shown.items()},
    }


# ---------------------------------------------------------------------------
# Render
# ---------------------------------------------------------------------------
def render(vals: dict) -> dict:
    df = vals["df"]
    groups = vals["groups"]
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    with plt.rc_context(RC):
        fig, axes = plt.subplots(NROWS, NCOLS, figsize=FIGSIZE)
        for idx, (_, g) in enumerate(groups):
            ax = axes.flat[idx]
            g = g.sort_values("site")
            sites = g["site"].to_numpy()
            freq = g["firing_frequency"].to_numpy()
            ax.bar(np.arange(len(sites)), freq, width=0.68, color=TEAL, edgecolor="none")

            ax.set_xticks(np.arange(len(sites)))
            ax.set_xticklabels([str(s) for s in sites])
            ax.set_ylim(0, 1)
            ax.set_yticks([0.0, 0.5, 1.0])
            ax.set_yticklabels(["0.0", "0.5", "1.0"])

            batch, _, islet = g.iloc[0][["batch", "mouse", "islet"]]
            ax.set_title(f"{batch} \u00b7 {islet}", fontsize=7, pad=3)

            for sp in ["top", "right"]:
                ax.spines[sp].set_visible(False)
            ax.tick_params(direction="out", pad=1.5)

            if idx % NCOLS == 0:
                ax.set_ylabel("Fraction of waves")

        for j in range(len(groups), NROWS * NCOLS):
            axes.flat[j].axis("off")

        fig.tight_layout(h_pad=1.4, w_pad=1.0)

        outputs = {}
        for ext in ("pdf", "png", "svg"):
            path = OUT_DIR / f"FigS2.{ext}"
            kwargs = {"facecolor": "white"}
            if ext == "png":
                kwargs["dpi"] = PNG_DPI
            fig.savefig(path, **kwargs)
            outputs[ext] = {
                "path": path.name,
                "bytes": path.stat().st_size,
                "sha256": sha256_file(path),
            }
        plt.close(fig)

    png_w, png_h = png_size(OUT_DIR / "FigS2.png")
    outputs["png"]["width_px"] = png_w
    outputs["png"]["height_px"] = png_h
    outputs["png"]["dpi"] = PNG_DPI
    outputs["figsize_in"] = list(FIGSIZE)
    return outputs


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main() -> int:
    print("=" * 78)
    print("Figure S2 single-panel render (40 per-islet occupancy panels) - final data")
    print(f"Sfigure_2 root : {SFIG_ROOT}")
    print(f"Output dir     : {OUT_DIR}")
    print(f"Python {platform.python_version()} | matplotlib {matplotlib.__version__} | numpy {np.__version__} | "
          f"pandas {pd.__version__}")
    print("=" * 78)

    vals = load_and_validate()

    print(f"Panels: {len(vals['groups'])} = {vals['n_b1']} Batch 1 + {vals['n_b2']} Batch 2; "
          f"grid {NROWS} x {NCOLS}, {NROWS * NCOLS - len(vals['groups'])} blank slots")
    print(f"Site rows: {len(vals['df'])} = 180 active + 5 zero-frequency sites in {len(vals['zero_panels'])} panels")
    print(f"Per-islet frequency sums: all 1.0; total classifiable waves: "
          f"{sum(p['n_classifiable_waves'] for p in vals['panel_info'])}")
    print(f"Dominant occupancy: median {vals['dom_median']:.2f}% | mean {vals['dom_mean']:.2f}% | "
          f">=50%: 21/40")
    print(f"Active-site K distribution: {vals['k_active']}")
    print(f"K distribution as shown (incl. zero bars): {vals['k_shown']}")
    m = vals["m1i3"]
    print(f"Final Batch 1 GCG M1-I3: {m['n_classifiable_waves']} waves, {m['n_sites_shown']} sites, "
          f"dominant site {m['dominant_site']} = {m['dominant_percent']:.2f}%")
    print("Zero-frequency sites:")
    for p in vals["panel_info"]:
        if p["n_zero_sites"]:
            zeros = [s for s, f in zip(p["sites"], p["firing_frequencies"]) if f == 0]
            print(f"  {p['batch']} {p['islet']}: site(s) {zeros}")

    outputs = render(vals)

    print("\nFiles written:")
    for ext in ("pdf", "png", "svg"):
        f = outputs[ext]
        extra = f" ({f['width_px']}x{f['height_px']} px @ {f['dpi']} dpi)" if ext == "png" else ""
        print(f"  {f['path']:12s} {f['bytes']:>8d} bytes{extra}  sha256={f['sha256'][:16]}...")
    print("Done.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
