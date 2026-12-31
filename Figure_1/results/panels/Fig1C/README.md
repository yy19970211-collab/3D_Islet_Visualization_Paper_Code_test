# Fig1C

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
