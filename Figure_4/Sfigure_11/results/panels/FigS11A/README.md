# FigS11A — automatic K-score (k = 5)

## Run

From the `Simplified_Code_SI` root:

```powershell
python Figure_4/Sfigure_11/run_all.py
```

or `python Figure_4/Sfigure_11/code/render_figs11_panels.py` after the three
S11 table scripts (`fig4_aux_knn.py`, `fig4_supp_metric_figures.py`,
`S11_direction_summary.py`).

## Inputs

- `Figure_4/Sfigure_11/results/tables/S11_Kscore_per_islet.csv`
- `Figure_4/Sfigure_11/results/tables/S11_metric_statistics.csv`
- `Figure_4/Sfigure_11/results/tables/S11_direction_concordance_by_islet.csv`

## Outputs (this folder)

- `FigS11A.pdf`, `FigS11A.png`, `FigS11A.svg`.
- `FigS11A_plot_data.xlsx` — sheets: README, `Kscore_per_islet`,
  `annotation_values`, `direction_concordance_by_islet`, `wave_counts`.

## Check

- 39 islets (23 GCG / 16 CYN); slow-free waves 1438 (GCG) and 1836 (CYN).
- GCG: median K 0.2834 → 0.3927; paired t P = 0.1252, Wilcoxon P = 0.1114.
  CYN: median K 0.3457 → 0.3020; paired t P = 0.4415, Wilcoxon P = 0.4332.
- Exploratory automatic readout; the manual P_delta in Figure 4E/4F is primary.
- `render_figs11_panels.py` asserts the plotted n and medians against
  `S11_metric_statistics.csv`.
