# FigS8E — 1 µM Glucagon, change in period (drug − 10G)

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
- `Figure_4/Sfigure_8/results/tables/S8_primary_cell_table_1uM_GCG.csv` is the
  same subset for the 1 µM Glucagon condition.

The plotted values are the per-cell `delta_min` (drug period − 10G period) of
the 286 paired cells, with the condition statistics from
`S8_primary_statistics.csv`.

## Outputs (this folder)

- `FigS8E.pdf`, `FigS8E.png`, `FigS8E.svg`.
- `FigS8E_plot_data.xlsx` — sheets: README, `deltaT_per_cell`,
  `period_by_condition_cell`, `condition_medians`, `annotation_values`.

## Check

- n = 286 paired cells; median 10G period 51.5 s → drug 38.0 s; median
  within-cell ΔT = −0.1833 min (−22.70%); 203 shorter / 78 longer (5 ties).
- Two-sided Wilcoxon P = 3.099e-16; paired t P = 6.385e-11.
- `Sfigure_8/code/render_figures.py` asserts the plotted n, median ΔT and
  median % change against the statistics table.
