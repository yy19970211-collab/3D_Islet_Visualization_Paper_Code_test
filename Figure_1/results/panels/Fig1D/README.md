# Fig1D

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
