#!/usr/bin/env python3
"""Build the clean per-panel ``*_plot_data.xlsx`` workbooks for Fig1C/D/E.

The workbooks are rebuilt from the tables in ``Figure_1/results/tables/`` and
the top-level manual-label count table.  They contain only the plotted values
(no statistics-only workbook, no image metadata, no manual-label copy).

Run:
    python Figure_1/code/build_plot_workbooks.py
"""
from __future__ import annotations

import re
import zipfile
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

CODE_DIR = Path(__file__).resolve().parent
FIG_ROOT = CODE_DIR.parent
PKG_ROOT = FIG_ROOT.parent
TABLES_DIR = FIG_ROOT / "results" / "tables"
PANELS_DIR = FIG_ROOT / "results" / "panels"
WIS_SOURCE_CSV = PKG_ROOT / "manual_labels" / "derived" / "Fig1B_WIS_counts.csv"

FIXED_DT = datetime(2026, 12, 31, 0, 0, 0)
FIXED_ZIP_DT = (2026, 12, 31, 0, 0, 0)
FIXED_ISO = "2026-12-31T00:00:00Z"

HEADER_FONT = Font(bold=True, size=10, color="1F3B40")
HEADER_FILL = PatternFill("solid", fgColor="D9E8EA")


def normalize_xlsx(path: Path) -> None:
    """Set fixed core-property and ZIP timestamps for deterministic workbooks."""
    tmp = path.with_name(path.name + ".tmp")
    with zipfile.ZipFile(path, "r") as zin, zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as zout:
        for item in zin.infolist():
            data = zin.read(item.filename)
            if item.filename == "docProps/core.xml":
                text = data.decode("utf-8")
                text, n = re.subn(
                    r"(<dcterms:modified[^>]*>)[^<]*(</dcterms:modified>)",
                    rf"\g<1>{FIXED_ISO}\g<2>",
                    text,
                )
                if n != 1:
                    raise ValueError(f"could not normalize modified timestamp in {path}")
                text = re.sub(
                    r"(<dcterms:created[^>]*>)[^<]*(</dcterms:created>)",
                    rf"\g<1>{FIXED_ISO}\g<2>",
                    text,
                )
                data = text.encode("utf-8")
            zi = zipfile.ZipInfo(item.filename, date_time=FIXED_ZIP_DT)
            zi.compress_type = zipfile.ZIP_DEFLATED
            zi.external_attr = item.external_attr
            zi.internal_attr = item.internal_attr
            zi.create_system = item.create_system
            zout.writestr(zi, data)
    tmp.replace(path)


def add_sheet(wb: Workbook, name: str, df: pd.DataFrame) -> None:
    ws = wb.create_sheet(name)
    ws.append([str(c) for c in df.columns])
    for cell in ws[1]:
        cell.font = HEADER_FONT
        cell.fill = HEADER_FILL
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
    for row in df.itertuples(index=False):
        values = []
        for v in row:
            if isinstance(v, (np.bool_, bool)):
                values.append(bool(v))
            elif isinstance(v, (np.integer,)):
                values.append(int(v))
            elif isinstance(v, (np.floating, float)):
                values.append(None if np.isnan(float(v)) else float(v))
            elif v is None or v is pd.NA:
                values.append(None)
            else:
                try:
                    values.append(None if pd.isna(v) else v)
                except (TypeError, ValueError):
                    values.append(v)
        ws.append(values)
    ws.freeze_panes = "A2"
    for idx, col in enumerate(df.columns, start=1):
        width = max(len(str(col)), *(len(str(x)) for x in df[col].tolist())) if len(df) else len(str(col))
        ws.column_dimensions[get_column_letter(idx)].width = min(max(width + 2, 10), 48)


def save_workbook(wb: Workbook, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    wb.properties.creator = "Simplified_Code_SI"
    wb.properties.lastModifiedBy = "Simplified_Code_SI"
    wb.properties.created = FIXED_DT
    wb.properties.modified = FIXED_DT
    wb.save(path)
    normalize_xlsx(path)


def frame_for_paired(null: pd.DataFrame) -> pd.DataFrame:
    return pd.DataFrame(
        {
            "batch": null["batch"],
            "instance": null["instance"],
            "K_active_sites": null["K_active_sites"].astype(int),
            "null_mean": null["null_mean"].astype(float),
            "observed_pdom": null["observed_pdom"].astype(float),
            "null_percent": null["null_mean"].astype(float) * 100.0,
            "observed_percent": null["observed_pdom"].astype(float) * 100.0,
        }
    )


def build_fig1c() -> list[str]:
    bar = pd.read_csv(TABLES_DIR / "Fig1C_representative_WIS_bar.csv")
    source = pd.read_csv(WIS_SOURCE_CSV)
    wb = Workbook()
    wb.remove(wb.active)
    add_sheet(wb, "WIS_bar_counts", bar)
    add_sheet(wb, "WIS_bar_source_counts", source)
    out = PANELS_DIR / "Fig1C" / "Fig1C_plot_data.xlsx"
    save_workbook(wb, out)
    return [out]


def build_fig1d() -> list[str]:
    hist = pd.read_csv(TABLES_DIR / "Fig1D_region_count_histogram.csv")
    null = pd.read_csv(TABLES_DIR / "Fig1E_equal_occupancy_null.csv")
    wb = Workbook()
    wb.remove(wb.active)
    add_sheet(wb, "K_histogram", hist)
    add_sheet(wb, "per_islet_cohort_input", null)
    out = PANELS_DIR / "Fig1D" / "Fig1D_plot_data.xlsx"
    save_workbook(wb, out)
    return [out]


def build_fig1e() -> list[str]:
    null = pd.read_csv(TABLES_DIR / "Fig1E_equal_occupancy_null.csv")
    box = pd.read_csv(TABLES_DIR / "Fig1E_dominant_occupancy_boxwhisker_data.csv")
    summary = pd.read_csv(TABLES_DIR / "Fig1D_1E_summary_stats.csv")
    keys = [
        "n_islets",
        "n_mice",
        "classifiable_waves",
        "observed_dominant_occupancy_median_percent",
        "observed_dominant_occupancy_mean_percent",
        "null_dominant_occupancy_median_percent",
        "null_dominant_occupancy_mean_percent",
        "n_islets_observed_gt_null",
        "n_islets_observed_lt_null",
        "observed_lt_null_islet",
        "mean_paired_difference",
        "mean_difference_95ci_low",
        "mean_difference_95ci_high",
        "cohens_dz",
        "p_value_paired_t",
    ]
    order = {k: i for i, k in enumerate(keys)}
    group = summary[summary["metric"].isin(keys)].copy()
    group["_order"] = group["metric"].map(order)
    group = group.sort_values("_order").drop(columns="_order").reset_index(drop=True)
    assert list(group["metric"]) == keys, list(group["metric"])
    group = group[["metric", "value", "unit", "notes"]]

    wb = Workbook()
    wb.remove(wb.active)
    add_sheet(wb, "per_islet_paired", frame_for_paired(null))
    add_sheet(wb, "boxwhisker_values", box)
    add_sheet(wb, "group_summary", group)
    out = PANELS_DIR / "Fig1E" / "Fig1E_plot_data.xlsx"
    save_workbook(wb, out)
    return [out]


FIG1C_README = """# Fig1C

## Run
From `Simplified_Code_SI/`:

```bash
python Figure_1/run_all.py
```

This panel's tables are written by `Figure_1/code/make_result_tables.py`, its
plot-data workbook by `Figure_1/code/build_plot_workbooks.py`, and its figure
by `Figure_1/code/render_fig1_panels.py`.

## Inputs
- `manual_labels/derived/Fig1B_WIS_counts.csv` (weighted initiation-region counts)
- `manual_labels/source/Figure_1/Figure_1_mannually_labelled.xlsx` (per-wave labels)
- `manual_labels/derived/fig1_baseline_wave_events.xlsx`, `fig1_site_identity.xlsx` (checks)
- `manual_labels/derived/FigS1C_WIS_frequencies.csv` (cross-check)
- `Figure_1/data/Fig1C_wave_windows.tsv` (wave-window coverage)
- `Figure_1/results/tables/Fig1C_representative_WIS_bar.csv`

## Outputs
- `Fig1C.pdf`, `Fig1C.png`, `Fig1C.svg`
- `Fig1C_plot_data.xlsx` (sheets: `WIS_bar_counts`, `WIS_bar_source_counts`)
- `Figure_1/results/tables/Fig1C_representative_WIS_bar.csv`
- `Figure_1/results/tables/Fig1C_representative_WIS_stats.csv`
- `Figure_1/results/tables/Fig1C_representative_cohort_check.csv`

## Check
- `WIS_bar_counts` equals `Fig1C_representative_WIS_bar.csv`; `WIS_bar_source_counts`
  equals the top-level `Fig1B_WIS_counts.csv`.
- The bar annotations are the fractions of 112 weighted waves:
  44.6, 12.9, 11.2, 11.6, 16.1 and 3.6 percent.
- `Figure_1/results/tables/Fig1_validation_checks.csv` contains the
  weighted-label, fraction-sum and representative-sample checks.
"""

FIG1D_README = """# Fig1D

## Run
From `Simplified_Code_SI/`:

```bash
python Figure_1/run_all.py
```

This panel's tables are written by `Figure_1/code/recompute_fig1_null.py` and
`Figure_1/code/make_result_tables.py`, its plot-data workbook by
`Figure_1/code/build_plot_workbooks.py`, and its figure by
`Figure_1/code/render_fig1_panels.py`.

## Inputs
- `manual_labels/derived/fig1_baseline_wave_events.xlsx`
- `manual_labels/derived/fig1_site_identity.xlsx`
- `Figure_1/results/tables/Fig1E_equal_occupancy_null.csv`

## Outputs
- `Fig1D.pdf`, `Fig1D.png`, `Fig1D.svg`
- `Fig1D_plot_data.xlsx` (sheets: `K_histogram`, `per_islet_cohort_input`)
- `Figure_1/results/tables/Fig1D_region_count_histogram.csv`
- `Figure_1/results/tables/Fig1D_region_count_stats.csv`

## Check
- The histogram has K = 2..7 with islet counts 1, 11, 8, 10, 7 and 3 (n = 40).
- `K_histogram` equals `Fig1D_region_count_histogram.csv`;
  `per_islet_cohort_input` equals `Fig1E_equal_occupancy_null.csv`.
- `Figure_1/results/tables/Fig1_validation_checks.csv` contains the
  distribution and per-islet recomputation checks.
"""

FIG1E_README = """# Fig1E

## Run
From `Simplified_Code_SI/`:

```bash
python Figure_1/run_all.py
```

The equal-occupancy null is regenerated by `Figure_1/code/recompute_fig1_null.py`
(B = 50,000, seed 20270211), the statistics tables by
`Figure_1/code/make_result_tables.py`, the plot-data workbook by
`Figure_1/code/build_plot_workbooks.py`, and the figure by
`Figure_1/code/render_fig1_panels.py`.

## Inputs
- `manual_labels/derived/fig1_baseline_wave_events.xlsx`
- `manual_labels/derived/fig1_site_identity.xlsx`
- `Figure_1/results/tables/Fig1E_equal_occupancy_null.csv`
- `Figure_1/results/tables/Fig1D_1E_summary_stats.csv`
- `Figure_1/results/tables/Fig1D_1E_paired_tests.csv`

## Outputs
- `Fig1E.pdf`, `Fig1E.png`, `Fig1E.svg`
- `Fig1E_plot_data.xlsx` (sheets: `per_islet_paired`, `boxwhisker_values`, `group_summary`)
- `Figure_1/results/tables/Fig1E_equal_occupancy_null.csv`
- `Figure_1/results/tables/Fig1E_equal_occupancy_null_qc.json`
- `Figure_1/results/tables/Fig1E_dominant_occupancy_per_islet.csv`
- `Figure_1/results/tables/Fig1E_dominant_occupancy_boxwhisker_data.csv`
- `Figure_1/results/tables/Fig1D_1E_summary_stats.csv`
- `Figure_1/results/tables/Fig1D_1E_paired_tests.csv`
- `Figure_1/results/tables/Fig1D_1E_per_islet_stats.csv`
- `Figure_1/results/tables/Fig1_cohort_summary.csv`

## Check
- The plotted medians are 30.5 percent (equal occupancy) and 50.0 percent
  (observed); the exact two-sided paired t-test P is 2.552e-12 (figure shows
  P < 0.001; t = 10.0009, df = 39).
- `per_islet_paired`, `boxwhisker_values` and `group_summary` are derived from
  the tables above; `Fig1E_dominant_occupancy_per_islet.csv` and
  `Fig1E_dominant_occupancy_boxwhisker_data.csv` are recomputed from the same
  events and seed as the null table.
- `Figure_1/results/tables/Fig1_validation_checks.csv` contains the null,
  paired-test and S2 cross-checks; the null configuration is in
  `Fig1E_equal_occupancy_null_qc.json`.
"""

PANEL_READMES = {"Fig1C": FIG1C_README, "Fig1D": FIG1D_README, "Fig1E": FIG1E_README}


def write_readmes() -> None:
    for panel, text in PANEL_READMES.items():
        out = PANELS_DIR / panel / "README.md"
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(text, encoding="utf-8", newline="\n")


def main() -> int:
    print("Building Figure 1 plot-data workbooks (Fig1C, Fig1D, Fig1E)")
    print("=" * 78)
    written = build_fig1c() + build_fig1d() + build_fig1e()
    write_readmes()
    for path in written:
        print(f"wrote {path.relative_to(FIG_ROOT)} ({path.stat().st_size} bytes)")
    for panel in PANEL_READMES:
        print(f"wrote {(PANELS_DIR / panel / 'README.md').relative_to(FIG_ROOT)}")
    print("done")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
