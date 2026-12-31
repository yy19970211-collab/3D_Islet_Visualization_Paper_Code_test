# Fig4C — firing period of dispersed δ cell, 100 nM GCG

This is the single location of the **Fig4C** panel and its plot-data workbook.
The statistics and inputs belong to the S8 pipeline and live only in
`Figure_4/Sfigure_8/`; they are not duplicated here.

## Run

From the `Simplified_Code_SI` root:

```powershell
python Figure_4/run_all.py
```

or the S8 entry directly:

```powershell
python Figure_4/Sfigure_8/run_all.py
python Figure_4/Sfigure_8/run_all.py --reuse-wavelet
```

The S8 entry needs Mathematica 13.2 for the wavelet step unless
`--reuse-wavelet` is used with existing `Sfigure_8/work/*/burst_all.csv`.

## Inputs

- `Figure_4/Sfigure_8/results/tables/S8_primary_cell_table_100nM_GCG.csv` —
  203 paired cells (period 10G, period drug, peaks).
- `Figure_4/Sfigure_8/results/tables/S8_primary_statistics.csv` — primary
  Wilcoxon / paired t statistics.
- `Figure_4/Sfigure_8/results/tables/S8_inclusion_counts.csv` — inclusion counts.
- Upstream data: `Figure_4/Sfigure_8/data/100nM_GCG/delta_calcium.mat` and
  `Sfigure_8/code/s8_config.py` (manual-QC list).

## Outputs (this folder)

- `Fig4C.pdf`, `Fig4C.png`, `Fig4C.svg`.
- `Fig4C_plot_data.xlsx` — sheets: README, `cell_periods` (10G and drug rows),
  `condition_medians` (10G and drug), `deltaT_per_cell_100nM_GCG`,
  `annotation_values`.

## Check

- n = 203 paired cells (231 recorded → 25 manual QC → 206 → 3 peak-dropped).
- Median period 54.5 → 41.0 s (0.9083 → 0.6833 min); median within-cell change
  −0.1333 min (−18.75%); 128 shorter / 69 longer.
- Two-sided Wilcoxon P = 1.659e-07; paired t P = 1.692e-04.
- `Sfigure_8/code/render_figures.py` asserts the plotted n and medians against
  the statistics table before rendering.
