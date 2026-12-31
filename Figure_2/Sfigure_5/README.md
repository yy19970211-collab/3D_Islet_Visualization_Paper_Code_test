# Sfigure_5 — FigS5

## Run

From the package root (`Simplified_Code_SI`):

```powershell
python Figure_2/Sfigure_5/run_all.py
```

Equivalently: `python Figure_2/run_all.py --set S5`. The shared statistical code is in `../code/` and shared inputs in `../data/`; no code or data is duplicated here.

## Inputs

- `../manual_labels/derived/wave_events.csv`, `../manual_labels/derived/site_identity.csv`
- `../data/2C/if22_islet_mapping.csv`

## Outputs

Tables in `Sfigure_5/results/tables/`:

- `FigS5_weighted_per_islet_all40.csv`, `FigS5_weighted_boxplot_summary_all40.csv`, `FigS5_weighted_group_summary.csv`, `FigS5_weighted_pairwise_tests.csv`, `FigS5_family_check.csv`, `FigS5_weighted_additivity_check.csv`

Panels:

- `results/panels/FigS5/` — `FigS5.pdf`, `FigS5.png`, `FigS5.svg`, `FigS5_plot_data.xlsx`, `README.md`

## Check

- `python Figure_2/code/build_plot_workbooks.py --only FigS5` rebuilds the plotting workbook(s) from `results/tables/`.
- `python Figure_2/code/verify_package.py --set S5`
- Each render script re-asserts the table consistency (sample sizes, medians, paired t-tests, family-adjusted P values) before drawing.

Note: The FigS5 render also cross-checks the Fig2C weighted summary table.
