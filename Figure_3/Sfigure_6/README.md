# Figure S6B — statistical reproduction

Reproduces the FigS6B descriptive calcium-trace tables and panel. S6A image
assets are not part of this statistical package.

## Run

From this directory:

```bash
python run_all.py
```

From the package root:

```bash
python Figure_3/Sfigure_6/run_all.py
```

`run_all.py` builds the tables, renders `FigS6B` and writes its plotting
workbook.

## Inputs

- `data/S5/data/calcium dynamics/Results_before.csv` — raw ROI traces, 2100 frames x 3 ROIs.
- `data/S5/data/calcium dynamics/Results_after.csv` — raw ROI traces, 1800 frames x 3 ROIs.

The two CSV files are the only data inputs. Normalisation follows the original
S6 analysis: for each phase, the three ROI columns are min-max normalised
jointly over the full raw series, and the first 1800 frames are used. Traces are
stacked for display as delta +0, beta_1 +1, beta_2 +2.

## Outputs

`results/tables/`:

- `S6B_calcium_traces_normalized.csv` — 1800 frames x 8 columns (frame, time_sec, six traces).
- `S6B_calcium_trace_summary.csv` — per phase x ROI descriptive summary (6 rows).
- `S6B_ablation_dynamics_summary.csv` — before/after descriptive ratios (9 rows).
- `S6_panel_manifest.csv` — panel manifest (1 row, S6B only).

`results/panels/FigS6B/`:

- `FigS6B.pdf`, `FigS6B.png` (300 dpi), `FigS6B.svg`
- `FigS6B_plot_data.xlsx` — canonical normalised traces, display-offset traces,
  series/offset key and raw ROI traces
- `README.md`

## Check

- `S6_build_trace_tables.py` requires 1800 plotted frames, 2100 raw before
  frames and 1800 raw after frames.
- `render_figs6_panels.py` re-derives the normalisation from the raw ROI tables
  and asserts that it reproduces the plot table and the summary tables.
- This panel is descriptive (one recording); no inferential test is performed.
