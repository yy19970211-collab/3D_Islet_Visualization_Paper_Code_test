# Figure 1 statistical reproduction package

This directory reproduces the quantitative Figure 1 panels **Fig1C, Fig1D,
Fig1E** and the supplementary **FigS2** (`Sfigure_2/`).  It contains only
statistics code, minimal tabular inputs and rendered statistical panels.
Image/video panels (Fig1A, Fig1B, Sfigure_1) and their assets are not part of
this package.

## Requirements

- Python 3.11+ (tested with CPython 3.12.10 on Windows)
- `numpy`, `pandas`, `scipy`, `matplotlib`, `openpyxl`
  (versions tested: numpy 2.5.5, pandas 3.1.2, scipy 1.18.1,
  matplotlib 3.11.2, openpyxl 3.1.5)

## Run

From the package root (`Simplified_Code_SI/`):

```bash
python Figure_1/run_all.py
```

or from inside `Figure_1/`:

```bash
python run_all.py
```

Add `--clean` to delete generated `results/tables`, `results/panels` and
`Sfigure_2/results/{tables,panels}` before running.  The run order is:

1. `code/recompute_fig1_null.py` - equal-occupancy null (B = 50,000,
   seed 20270211, PCG64) and derived Fig1E plotting tables.
2. `code/make_result_tables.py` - Figure 1C/1D/1E statistics tables and
   validation checks.
3. `code/build_plot_workbooks.py` - `Fig1C/D/E_plot_data.xlsx` and panel
   READMEs.
4. `code/render_fig1_panels.py` - `Fig1C.pdf/.png/.svg`,
   `Fig1D.pdf/.png/.svg`, `Fig1E.pdf/.png/.svg`.
5. `Sfigure_2/run_all.py` - Figure S2 tables, workbook and `FigS2` render.

## Inputs

The starting point is the provided manual-label and derived baseline tables.
There is no input-rebuilding step in this package.  All shared inputs are read
directly from the top-level `Simplified_Code_SI/manual_labels/` directory (they
are not copied into `Figure_1/`):

- `manual_labels/derived/fig1_baseline_wave_events.xlsx` - baseline wave
  events (Fig1D/Fig1E and cross-checks).
- `manual_labels/derived/fig1_site_identity.xlsx` - annotated sites.
- `manual_labels/derived/Fig1B_WIS_counts.csv` - weighted initiation-region
  counts used for the Fig1C bar.
- `manual_labels/derived/FigS1C_WIS_frequencies.csv` - per-islet site
  frequencies used for FigS2 and cross-checks.
- `manual_labels/source/Figure_1/Figure_1_mannually_labelled.xlsx` - 112-wave
  annotation used for Fig1C statistics and validation.

The only input kept under `Figure_1/data/` is the small tab-separated wave
window index `data/Fig1C_wave_windows.tsv` (115 rows), used for the Fig1C
wave-window coverage statistics.  No images, IMS/TIF/AVI files or demo assets
are stored here.

## Outputs

All statistics and plotting tables are flat files in `results/tables/`:

- `Fig1E_equal_occupancy_null.csv` - regenerated 40-islet null table.
- `Fig1E_equal_occupancy_null_qc.json` - null configuration, seed, hashes and
  summary.
- `Fig1E_dominant_occupancy_per_islet.csv` - per-islet observed/null plotting
  table.
- `Fig1E_dominant_occupancy_boxwhisker_data.csv` - rounded box-whisker plotting
  values.
- `Fig1C_representative_WIS_bar.csv` - representative occupancy bar.
- `Fig1C_representative_WIS_stats.csv` - representative descriptive statistics.
- `Fig1C_representative_cohort_check.csv` - representative-versus-baseline
  checks.
- `Fig1D_region_count_histogram.csv` - K distribution.
- `Fig1D_region_count_stats.csv` - K distribution with percentages.
- `Fig1D_1E_summary_stats.csv` - summary metrics for Fig1D/Fig1E.
- `Fig1D_1E_paired_tests.csv` - paired t-test, exact Wilcoxon and sign test.
- `Fig1D_1E_per_islet_stats.csv` - per-islet observed/null statistics.
- `Fig1_cohort_summary.csv` - summary metrics.
- `Fig1_validation_checks.csv` - statistical consistency checks (19 rows).

Each statistical panel has one folder under `results/panels/<PanelID>/` with
`<PanelID>.pdf`, `<PanelID>.png` (300 dpi), `<PanelID>.svg`,
`<PanelID>_plot_data.xlsx` and a short `README.md`:

- `results/panels/Fig1C/` - representative initiation-region occupancy bar.
- `results/panels/Fig1D/` - recurrent-region count histogram.
- `results/panels/Fig1E/` - paired observed/equal-occupancy occupancy.
- `Sfigure_2/results/panels/FigS2/` - 40-panel per-islet occupancy bars;
  its seven tables are in `Sfigure_2/results/tables/`.

The plot-data workbooks are rebuilt from the tables (not copied from an older
package): Fig1C holds the bar counts and source counts; Fig1D holds the
histogram and 40-islet input; Fig1E holds the paired values, box-whisker values
and summary-metrics subset (`group_summary`); FigS2 holds the site bars and
panel order.

## Check

- `run_all.py` runs all scripts and exits non-zero if a step fails.
- `code/make_result_tables.py` asserts the null-table SHA256
  (`5d1f4cef...b7c7`), recomputes per-islet K/observed occupancy from the
  baseline events, and validates all 19 checks; `S2` validates 8 further checks.
- Key results: Fig1C bar labels 44.6/12.9/11.2/11.6/16.1/3.6%; Fig1D counts
  K = 2..7 -> 1/11/8/10/7/3; Fig1E medians 30.5% (null) vs 50.0% (observed),
  paired t = 10.0009, df = 39, P = 2.552e-12 (figure shows P < 0.001).
- `Sfigure_2/results/tables/S2_vs_Fig1DE_consistency.csv` records the
  per-islet agreement between FigS2 and Fig1D/1E.
- All checks must pass with zero failures when `run_all.py` is rerun.
