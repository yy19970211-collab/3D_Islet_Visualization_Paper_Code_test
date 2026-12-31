# Figure S2 statistical reproduction package

This directory reproduces the quantitative supplementary panel **FigS2**
(40 per-islet initiation-region occupancy bars).  It is run automatically by
`Figure_1/run_all.py`.

## Requirements

- Python 3.11+ (tested with CPython 3.12.10 on Windows)
- `numpy`, `pandas`, `matplotlib`, `openpyxl`
  (versions tested: numpy 2.5.5, pandas 3.1.2, matplotlib 3.11.2,
  openpyxl 3.1.5)

## Run

From the package root (`Simplified_Code_SI/`):

```bash
python Figure_1/Sfigure_2/run_all.py
```

or from inside `Sfigure_2/`:

```bash
python run_all.py
```

`Figure_1/results/tables/` (in particular `Fig1E_equal_occupancy_null.csv`)
must exist first; `Figure_1/run_all.py` creates it.  Add `--clean` to remove
this directory's generated tables and panel folder before running.

Order:

1. `code/make_s2_result_tables.py` - S2 tables and consistency checks.
2. `code/build_plot_workbooks.py` - `FigS2_plot_data.xlsx` and panel README.
3. `code/render_FigS2.py` - `FigS2.pdf/.png/.svg`.

## Inputs

All inputs are read directly from the shared top-level
`Simplified_Code_SI/manual_labels/` directory and `Figure_1/results/tables/`:

- `manual_labels/derived/FigS1C_WIS_frequencies.csv` - site-level per-islet
  frequencies (185 rows, 40 islets).
- `manual_labels/derived/fig1_baseline_wave_events.xlsx` - baseline wave events
  used to recompute and verify the frequencies.
- `Figure_1/results/tables/Fig1E_equal_occupancy_null.csv` - per-islet
  N_waves, K_active_sites and observed occupancy for cross-checks.

## Outputs

Panel folder `results/panels/FigS2/`:

- `FigS2.pdf`, `FigS2.png` (300 dpi), `FigS2.svg`
- `FigS2_plot_data.xlsx` (sheets: `per_islet_bars`, `panel_order`)
- `README.md`

Tables in `results/tables/`:

- `S2_per_islet_WIS_bars.csv` - site-level bar values (verbatim copy of the
  top-level frequency table).
- `S2_panel_order.csv` - panel order 1-40 and per-islet summary.
- `S2_per_islet_summary_stats.csv` - per-islet summary including entropy.
- `S2_cohort_summary_stats.csv` - summary metrics.
- `S2_zero_frequency_sites.csv` - five zero-frequency site rows.
- `S2_vs_Fig1DE_consistency.csv` - per-islet agreement with Fig1D/1E.
- `S2_validation_checks.csv` - 8 consistency checks.

## Check

- `make_s2_result_tables.py` verifies 40 panels, 185 site rows (180 active +
  5 zero-frequency), frequency sums of 1.0, active-site counts equal to Fig1D
  K, dominant frequencies equal to Fig1E observed occupancy, and full
  reproducibility from the baseline wave events; all 8 checks must pass.
- `render_FigS2.py` re-validates the panel order, the 7 x 6 layout (2 blank
  slots), and the summary/validation tables before rendering.
- Key values: dominant occupancy median 50.0% and mean 53.10%; active-site
  K distribution `2:1; 3:11; 4:8; 5:10; 6:7; 7:3`; 1,572 classifiable waves.
