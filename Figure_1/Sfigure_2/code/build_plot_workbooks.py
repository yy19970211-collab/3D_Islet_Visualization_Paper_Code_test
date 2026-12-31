#!/usr/bin/env python3
"""Build the clean ``FigS2_plot_data.xlsx`` workbook and panel README.

The workbook is rebuilt from the tables in
``Figure_1/Sfigure_2/results/tables/``.  Run:

    python Figure_1/Sfigure_2/code/build_plot_workbooks.py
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
SFIG_ROOT = CODE_DIR.parent
TABLES_DIR = SFIG_ROOT / "results" / "tables"
PANEL_DIR = SFIG_ROOT / "results" / "panels" / "FigS2"

FIXED_DT = datetime(2026, 12, 31, 0, 0, 0)
FIXED_ZIP_DT = (2026, 12, 31, 0, 0, 0)
FIXED_ISO = "2026-12-31T00:00:00Z"

HEADER_FONT = Font(bold=True, size=10, color="1F3B40")
HEADER_FILL = PatternFill("solid", fgColor="D9E8EA")


def normalize_xlsx(path: Path) -> None:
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


README = """# FigS2

## Run
From `Simplified_Code_SI/`:

```bash
python Figure_1/run_all.py
```

`Figure_1/run_all.py` first writes the Figure 1 tables, then runs
`Figure_1/Sfigure_2/run_all.py` (tables, plot-data workbook, figure).  The
Figure S2 tables can be rebuilt separately with:

```bash
python Figure_1/Sfigure_2/code/make_s2_result_tables.py
python Figure_1/Sfigure_2/code/build_plot_workbooks.py
python Figure_1/Sfigure_2/code/render_FigS2.py
```

## Inputs
- `manual_labels/derived/FigS1C_WIS_frequencies.csv`
- `manual_labels/derived/fig1_baseline_wave_events.xlsx`
- `Figure_1/results/tables/Fig1E_equal_occupancy_null.csv`

## Outputs
- `FigS2.pdf`, `FigS2.png`, `FigS2.svg`
- `FigS2_plot_data.xlsx` (sheets: `per_islet_bars`, `panel_order`)
- `Figure_1/Sfigure_2/results/tables/S2_per_islet_WIS_bars.csv`
- `Figure_1/Sfigure_2/results/tables/S2_panel_order.csv`
- `Figure_1/Sfigure_2/results/tables/S2_per_islet_summary_stats.csv`
- `Figure_1/Sfigure_2/results/tables/S2_cohort_summary_stats.csv` - summary metrics
- `Figure_1/Sfigure_2/results/tables/S2_zero_frequency_sites.csv`
- `Figure_1/Sfigure_2/results/tables/S2_vs_Fig1DE_consistency.csv`
- `Figure_1/Sfigure_2/results/tables/S2_validation_checks.csv`

## Check
- The figure has 40 panels in a 7 x 6 grid (2 blank slots), 185 site rows
  (180 active + 5 zero-frequency sites), and per-islet frequency sums of 1.0.
- `per_islet_bars` equals `S2_per_islet_WIS_bars.csv`; `panel_order` equals
  `S2_panel_order.csv`.
- The S2 frequencies are reproducible from the baseline wave events and match
  the Figure 1D/1E per-islet tables (see `S2_vs_Fig1DE_consistency.csv` and
  `S2_validation_checks.csv`).
"""


def main() -> int:
    print("Building Figure S2 plot-data workbook (FigS2)")
    print("=" * 78)
    bars = pd.read_csv(TABLES_DIR / "S2_per_islet_WIS_bars.csv")
    order = pd.read_csv(TABLES_DIR / "S2_panel_order.csv")
    wb = Workbook()
    wb.remove(wb.active)
    add_sheet(wb, "per_islet_bars", bars)
    add_sheet(wb, "panel_order", order)
    PANEL_DIR.mkdir(parents=True, exist_ok=True)
    out = PANEL_DIR / "FigS2_plot_data.xlsx"
    wb.properties.creator = "Simplified_Code_SI"
    wb.properties.lastModifiedBy = "Simplified_Code_SI"
    wb.properties.created = FIXED_DT
    wb.properties.modified = FIXED_DT
    wb.save(out)
    normalize_xlsx(out)
    (PANEL_DIR / "README.md").write_text(README, encoding="utf-8", newline="\n")
    print(f"wrote {out.relative_to(SFIG_ROOT)} ({out.stat().st_size} bytes)")
    print(f"wrote {(PANEL_DIR / 'README.md').relative_to(SFIG_ROOT)}")
    print("done")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
