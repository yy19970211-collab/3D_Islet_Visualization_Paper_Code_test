"""Build the result tables for Figure S6B (calcium dynamics).

Inputs (ImageJ ROI measurements, read-only):
  Sfigure_6/data/S5/data/calcium dynamics/Results_before.csv   (2100 frames x 3 ROIs)
  Sfigure_6/data/S5/data/calcium dynamics/Results_after.csv    (1800 frames x 3 ROIs)

Normalisation follows the original S6 analysis: the whole 3-ROI matrix is
normalised jointly per phase by the full-series min/max
    normalizes[vec_] := (vec - Min[vec]) / (Max[vec] - Min[vec]),
across all three ROI columns, and the first 1800 frames are plotted as stacked
traces ("Time (sec)" is the frame index).  This script reproduces the plot table
and adds a descriptive summary.  S6B is a single representative recording, so
there is no inferential test.

Outputs (flat tables in ``Sfigure_6/results/tables/``):
  S6B_calcium_traces_normalized.csv
  S6B_calcium_trace_summary.csv
  S6B_ablation_dynamics_summary.csv
  S6_panel_manifest.csv

Run from anywhere:
    python Sfigure_6/code/S6_build_trace_tables.py
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

N_PLOT_FRAMES = 1800  # original S6 analysis: first 1800 frames


FIG_ROOT = Path(__file__).resolve().parents[2]
S6 = FIG_ROOT / "Sfigure_6"
DATA = S6 / "data" / "S5" / "data" / "calcium dynamics"
TABLES = S6 / "results" / "tables"
TABLES.mkdir(parents=True, exist_ok=True)

ROIS = ["delta", "beta_1", "beta_2"]
PHASES = {
    "before": {"file": "Results_before.csv", "raw_cols": ["delta", "beta 1", "beta 2"]},
    "after": {"file": "Results_after.csv", "raw_cols": ["delta", "beta_1", "beta_2"]},
}


def write_csv(df: pd.DataFrame, path: Path) -> None:
    df.to_csv(path, index=False, lineterminator="\n")
    print(f"wrote {path.relative_to(FIG_ROOT)}  ({len(df)} rows)")


def load_phase(phase: str) -> pd.DataFrame:
    spec = PHASES[phase]
    raw = pd.read_csv(DATA / spec["file"])
    if raw.shape[1] != 4:
        raise ValueError(f"{spec['file']}: expected 4 columns, found {raw.shape[1]}")
    frame = raw.iloc[:, 0].astype(int).to_numpy()
    if not np.array_equal(frame, np.arange(1, len(raw) + 1)):
        raise ValueError(f"{spec['file']}: first column is not the frame index 1..N")
    out = pd.DataFrame({"frame": frame})
    for name, col in zip(ROIS, spec["raw_cols"]):
        out[name] = raw[col].astype(float).to_numpy()
    return out


def main() -> None:
    loaded = {phase: load_phase(phase) for phase in PHASES}

    # ---- normalised plot table (first 1800 frames; global min/max per phase) ----
    plot_cols = {"frame": np.arange(1, N_PLOT_FRAMES + 1), "time_sec": np.arange(1, N_PLOT_FRAMES + 1)}
    for phase in ("before", "after"):
        df = loaded[phase]
        mat = df[ROIS].to_numpy(float)
        lo, hi = mat.min(), mat.max()
        norm_mat = (mat - lo) / (hi - lo)
        for i, roi in enumerate(ROIS):
            plot_cols[f"{phase}_{roi}"] = norm_mat[:N_PLOT_FRAMES, i]
    trace_df = pd.DataFrame(plot_cols)
    write_csv(trace_df, TABLES / "S6B_calcium_traces_normalized.csv")

    # ---- descriptive summary per phase x ROI ----
    summary_rows = []
    dyn_rows = []
    for phase in ("before", "after"):
        df = loaded[phase]
        mat = df[ROIS].to_numpy(float)
        lo, hi = mat.min(), mat.max()
        norm_mat = (mat - lo) / (hi - lo)
        for i, roi in enumerate(ROIS):
            v = df[roi].to_numpy(float)
            n = norm_mat[:N_PLOT_FRAMES, i]
            summary_rows.append({
                "phase": phase,
                "roi": roi,
                "normalization": "global_per_phase_all_3_ROIs",
                "n_frames_total": int(len(v)),
                "n_frames_plotted": int(N_PLOT_FRAMES),
                "raw_min_full": float(v.min()),
                "raw_max_full": float(v.max()),
                "raw_range_full": float(v.max() - v.min()),
                "raw_mean_full": float(v.mean()),
                "global_raw_min_all_rois": float(lo),
                "global_raw_max_all_rois": float(hi),
                "normalized_mean_plotted": float(n.mean()),
                "normalized_sd_plotted": float(n.std(ddof=1)),
                "normalized_min_plotted": float(n.min()),
                "normalized_max_plotted": float(n.max()),
                "peak_frame_plotted": int(np.argmax(n) + 1),
            })
    summary = pd.DataFrame(summary_rows)
    write_csv(summary, TABLES / "S6B_calcium_trace_summary.csv")

    # ---- phase-level comparison of dynamic range (descriptive only, n = 1 recording) ----
    for metric in ("raw_range_full", "normalized_sd_plotted", "raw_mean_full"):
        for roi in ROIS:
            b = float(summary[(summary.phase == "before") & (summary.roi == roi)][metric].iloc[0])
            a = float(summary[(summary.phase == "after") & (summary.roi == roi)][metric].iloc[0])
            dyn_rows.append({
                "metric": metric,
                "roi": roi,
                "before": b,
                "after": a,
                "after_to_before_ratio": a / b if b != 0 else np.nan,
            })
    write_csv(pd.DataFrame(dyn_rows), TABLES / "S6B_ablation_dynamics_summary.csv")

    # ---- panel manifest ----
    # Only S6B is part of this statistical package; S6A image assets are not shipped.
    manifest = pd.DataFrame([
        {
            "panel": "S6B",
            "content": "Normalised calcium traces of the targeted delta cell and two beta cells before and "
                       "after ablation (first 1800 frames; stacked with +0/+1/+2 baseline offsets).",
            "input_files": "Sfigure_6/data/S5/data/calcium dynamics/Results_before.csv; Results_after.csv",
            "n_recordings": 1,
            "inferential_test": "None (representative validation recording; descriptive summary only)",
            "figure_file": "Sfigure_6/results/panels/FigS6B/FigS6B.pdf",
        },
    ])
    write_csv(manifest, TABLES / "S6_panel_manifest.csv")

    print("\n--- S6 trace summary ---")
    print(summary[["phase", "roi", "n_frames_total", "raw_range_full",
                   "normalized_sd_plotted", "peak_frame_plotted"]].round(3).to_string(index=False))
    print("\n--- S6 dynamic-range comparison (descriptive, n=1 recording) ---")
    print(pd.DataFrame(dyn_rows).round(4).to_string(index=False))


if __name__ == "__main__":
    main()
