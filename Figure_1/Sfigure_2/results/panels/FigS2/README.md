# FigS2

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
