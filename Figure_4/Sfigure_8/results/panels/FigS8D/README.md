# FigS8D — 100 nM CYN, change in period (drug − 10G)

## Run

From the `Simplified_Code_SI` root:

```powershell
python Figure_4/run_all.py
```

or `python Figure_4/Sfigure_8/run_all.py` (add `--reuse-wavelet` to reuse
existing `Sfigure_8/work/*/burst_all.csv`; Mathematica is otherwise required).

## Inputs

- `Figure_4/Sfigure_8/results/tables/S8_primary_cell_table_all_conditions.csv`
- `Figure_4/Sfigure_8/results/tables/S8_primary_statistics.csv`
- `Figure_4/Sfigure_8/results/tables/S8_inclusion_counts.csv`
- `Figure_4/Sfigure_8/results/tables/S8_primary_cell_table_100nM_CYN.csv` is the
  same subset for the 100 nM CYN condition.

The plotted values are the per-cell `delta_min` (drug period − 10G period) of
the 129 paired cells, with the condition statistics from
`S8_primary_statistics.csv`.

## Outputs (this folder)

- `FigS8D.pdf`, `FigS8D.png`, `FigS8D.svg`.
- `FigS8D_plot_data.xlsx` — sheets: README, `deltaT_per_cell`,
  `period_by_condition_cell`, `condition_medians`, `annotation_values`.

## Check

- n = 129 paired cells; median 10G period 63.5 s → drug 60.0 s; median
  within-cell ΔT = +0.025 min (+2.38%); 60 shorter / 69 longer.
- Two-sided Wilcoxon P = 0.3768; paired t P = 0.0501.
- `Sfigure_8/code/render_figures.py` asserts the plotted n, median ΔT and
  median % change against the statistics table.
