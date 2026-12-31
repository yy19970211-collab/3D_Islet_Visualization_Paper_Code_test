"""Build the per-panel plotting workbooks from the flat result tables.

Each statistical panel gets ``results/panels/<PanelID>/<PanelID>_plot_data.xlsx``.
The data sheets are written from the CSV tables in the figure's ``results/tables``
directory; for FigS6B the workbook additionally contains the derived display
offsets (+0/+1/+2) and the raw full-series ROI traces used by the renderer.

Usage (from anywhere):
    python Figure_3/code/build_plot_data_workbooks.py
    python Figure_3/code/build_plot_data_workbooks.py --panels Fig3B Fig3C Fig3D
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
from openpyxl.styles import Alignment, Font
from openpyxl.utils import get_column_letter

FIG_ROOT = Path(__file__).resolve().parents[1]
S6 = FIG_ROOT / "Sfigure_6"
S7 = FIG_ROOT / "Sfigure_7"

ROIS = ["delta", "beta_1", "beta_2"]
OFFSETS = {"delta": 0.0, "beta_1": 1.0, "beta_2": 2.0}


def _cell(v):
    if v is None:
        return None
    if isinstance(v, (float, np.floating)) and np.isnan(v):
        return None
    if isinstance(v, (bool, np.bool_)):
        return bool(v)
    if isinstance(v, (int, np.integer)):
        return int(v)
    if isinstance(v, (float, np.floating)):
        return float(v)
    if pd.isna(v):
        return None
    return v


def _write_sheet(wb, name: str, df: pd.DataFrame) -> None:
    ws = wb.create_sheet(title=name)
    ws.append([str(c) for c in df.columns])
    for row in df.itertuples(index=False, name=None):
        ws.append([_cell(v) for v in row])
    for c in ws[1]:
        c.font = Font(bold=True)
    ws.freeze_panes = "A2"
    for j, col in enumerate(df.columns, start=1):
        nonnull = df[col].dropna()
        if len(nonnull):
            width = max(len(str(col)), int(nonnull.astype(str).str.len().max()))
        else:
            width = len(str(col))
        ws.column_dimensions[get_column_letter(j)].width = min(max(width + 2, 10), 42)


def _write_readme(wb, panel: str, rows: list[tuple[str, str]]) -> None:
    ws = wb.create_sheet(title="README")
    for key, value in rows:
        ws.append([key, value])
    ws.column_dimensions["A"].width = 20
    ws.column_dimensions["B"].width = 100
    for row in ws.iter_rows():
        row[1].alignment = Alignment(wrap_text=True, vertical="top")


def _new_wb():
    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    return wb


def _save(wb, panel_dir: Path, panel: str) -> None:
    panel_dir.mkdir(parents=True, exist_ok=True)
    path = panel_dir / f"{panel}_plot_data.xlsx"
    wb.save(path)
    print(f"wrote {path.relative_to(FIG_ROOT)}")


def build_fig3(panel: str) -> None:
    tables = FIG_ROOT / "results" / "tables"
    panel_dir = FIG_ROOT / "results" / "panels" / panel
    specs = {
        "Fig3B": [
            ("3B_WIS_site_fractions", "3B_WIS_site_fractions.csv"),
            ("3B_WIS_grouped_fractions", "3B_WIS_grouped_fractions.csv"),
        ],
        "Fig3C": [
            ("3C_targeted_site_per_islet", "3C_targeted_site_per_islet.csv"),
            ("3CD_summary_plot_table", "3CD_summary_plot_table.csv"),
        ],
        "Fig3D": [
            ("3D_competitor_per_islet", "3D_competitor_per_islet.csv"),
            ("3CD_summary_plot_table", "3CD_summary_plot_table.csv"),
        ],
    }[panel]
    wb = _new_wb()
    _write_readme(wb, panel, [
        ("figure", "Figure 3"),
        ("panel", panel),
        ("description", "Plot-data workbook for the statistical panel; all data sheets are copied "
                        "from the flat CSV tables."),
        ("source_tables", "; ".join(f"results/tables/{f}" for _, f in specs)),
        ("sheet_guide", "; ".join(f"{name} = {f}" for name, f in specs)),
        ("build_script", "code/build_plot_data_workbooks.py"),
    ])
    for sheet, fname in specs:
        _write_sheet(wb, sheet, pd.read_csv(tables / fname))
    _save(wb, panel_dir, panel)


def build_s6b() -> None:
    s6 = S6
    tables = s6 / "results" / "tables"
    panel = "FigS6B"
    panel_dir = s6 / "results" / "panels" / panel
    data_dir = s6 / "data" / "S5" / "data" / "calcium dynamics"
    wb = _new_wb()
    _write_readme(wb, panel, [
        ("figure", "Figure S6"),
        ("panel", panel),
        ("description", "Plot-data workbook for the normalised calcium-trace panel."),
        ("source_tables", "Sfigure_6/results/tables/S6B_calcium_traces_normalized.csv; "
                          "Sfigure_6/results/tables/S6B_calcium_trace_summary.csv; "
                          "Sfigure_6/results/tables/S6B_ablation_dynamics_summary.csv; "
                          "Sfigure_6/data/S5/data/calcium dynamics/Results_before.csv; "
                          "Results_after.csv"),
        ("units", "normalised intensity (0-1) per phase; display sheets add +0 (delta), "
                  "+1 (beta_1), +2 (beta_2)."),
        ("sheet_guide", "S6B_calcium_traces_normalized = canonical normalised traces (1800 frames); "
                        "Display_series_offset = normalised trace + display offset; "
                        "Series_offset_key = series/offset mapping; "
                        "Raw_ROI_traces_before / Raw_ROI_traces_after = raw full-series ROI traces."),
        ("build_script", "code/build_plot_data_workbooks.py"),
    ])
    trace = pd.read_csv(tables / "S6B_calcium_traces_normalized.csv")
    _write_sheet(wb, "S6B_calcium_traces_normalized", trace)

    disp = trace[["frame", "time_sec"]].copy()
    for phase in ("before", "after"):
        for roi in ROIS:
            disp[f"{phase}_{roi}_display"] = trace[f"{phase}_{roi}"].to_numpy(float) + OFFSETS[roi]
    _write_sheet(wb, "Display_series_offset", disp)

    key_rows = []
    for phase in ("before", "after"):
        for roi in ROIS:
            key_rows.append({
                "series": f"{phase}_{roi}",
                "phase": phase,
                "roi": roi,
                "source_column": f"{phase}_{roi}",
                "archived_offset": OFFSETS[roi],
                "display_column": f"{phase}_{roi}_display",
                "archived_legend_label": {"delta": "\u03b4 Cell", "beta_1": "\u03b2 Cell 1",
                                          "beta_2": "\u03b2 Cell 2"}[roi],
                "final_figure_note": {
                    "delta": "bottom red trace; final PDF label \u201c\u03b4 Cell\u201d matches archived stacking",
                    "beta_1": "archived stacking puts beta_1 at +1 (middle); final PDF labels the middle blue trace \u201c\u03b2 Cell 2\u201d",
                    "beta_2": "archived stacking puts beta_2 at +2 (upper); final PDF labels the upper blue trace \u201c\u03b2 Cell 1\u201d",
                }[roi],
            })
    _write_sheet(wb, "Series_offset_key", pd.DataFrame(key_rows))

    raw_before = pd.read_csv(data_dir / "Results_before.csv")
    raw_after = pd.read_csv(data_dir / "Results_after.csv")
    raw_map = {
        "Raw_ROI_traces_before": (raw_before, {"delta": "delta", "beta_1": "beta 1", "beta_2": "beta 2"}),
        "Raw_ROI_traces_after": (raw_after, {"delta": "delta", "beta_1": "beta_1", "beta_2": "beta_2"}),
    }
    for sheet, (raw, colmap) in raw_map.items():
        out = pd.DataFrame({"frame": raw.iloc[:, 0].astype(int).to_numpy()})
        for roi in ROIS:
            out[roi] = raw[colmap[roi]].astype(float).to_numpy()
        _write_sheet(wb, sheet, out)
    _save(wb, panel_dir, panel)


def build_s7(panel: str) -> None:
    tables = S7 / "results" / "tables"
    panel_dir = S7 / "results" / "panels" / panel
    specs = {
        "FigS7A": [
            ("S7A_WIS_complete_panels", "S7A_WIS_complete_panels.csv"),
            ("S7A_panel_to_islet", "S7A_panel_to_islet.csv"),
        ],
        "FigS7B": [
            ("S7B_knn_islet_scores_k5", "S7B_knn_islet_scores_k5.csv"),
            ("S7B_knn_islet_scores_all_k", "S7B_knn_islet_scores_all_k.csv"),
        ],
    }[panel]
    wb = _new_wb()
    _write_readme(wb, panel, [
        ("figure", "Figure S7"),
        ("panel", panel),
        ("description", "Plot-data workbook for the statistical panel; all data sheets are copied "
                        "from the flat CSV tables."),
        ("source_tables", "; ".join(f"Sfigure_7/results/tables/{f}" for _, f in specs)),
        ("sheet_guide", "; ".join(f"{name} = {f}" for name, f in specs)),
        ("build_script", "code/build_plot_data_workbooks.py"),
    ])
    for sheet, fname in specs:
        _write_sheet(wb, sheet, pd.read_csv(tables / fname))
    _save(wb, panel_dir, panel)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0] if __doc__ else None)
    ap.add_argument("--panels", nargs="+", default=None,
                    choices=["Fig3B", "Fig3C", "Fig3D", "FigS6B", "FigS7A", "FigS7B"])
    args = ap.parse_args()
    selected = args.panels or ["Fig3B", "Fig3C", "Fig3D", "FigS6B", "FigS7A", "FigS7B"]
    for panel in selected:
        if panel in ("Fig3B", "Fig3C", "Fig3D"):
            build_fig3(panel)
        elif panel == "FigS6B":
            build_s6b()
        else:
            build_s7(panel)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
