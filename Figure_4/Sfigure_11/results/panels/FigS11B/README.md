# FigS11B — automatic δ-proximal wave fraction (P_ori_auto, k = 5, α = 0.05)

## Run

From the `Simplified_Code_SI` root:

```powershell
python Figure_4/Sfigure_11/run_all.py
```

or `python Figure_4/Sfigure_11/code/render_figs11_panels.py` after the three
S11 table scripts (`fig4_aux_knn.py`, `fig4_supp_metric_figures.py`,
`S11_direction_summary.py`).

## Inputs

- `Figure_4/Sfigure_11/results/tables/S11_PoriAuto_per_islet_k5.csv`
- `Figure_4/Sfigure_11/results/tables/S11_aux_per_islet.csv`
- `Figure_4/Sfigure_11/results/tables/S11_manual_vs_auto_per_islet.csv`
- `Figure_4/Sfigure_11/results/tables/S11_metric_statistics.csv`
- `Figure_4/Sfigure_11/results/tables/S11_aux_k_sensitivity_statistics.csv`
- `Figure_4/Sfigure_11/results/tables/S11_Kscore_per_islet.csv` (wave counts)
- `Figure_4/Sfigure_11/results/tables/S11_direction_concordance_by_islet.csv`

## Outputs (this folder)

- `FigS11B.pdf`, `FigS11B.png`, `FigS11B.svg`.
- `FigS11B_plot_data.xlsx` — sheets: README, `PoriAuto_per_islet_k5`,
  `PoriAuto_all_k_per_islet`, `manual_vs_auto_per_islet`, `annotation_values`,
  `wave_counts`.

## Check

- 39 islets (23 GCG / 16 CYN); slow-free waves 1438 (GCG) and 1836 (CYN).
- GCG: median P_ori_auto 0.8286 → 0.8421; paired t P = 0.0539, Wilcoxon
  P = 0.0392. CYN: median 0.8402 → 0.9221; paired t P = 0.2954, Wilcoxon
  P = 0.1439.
- Exploratory automatic readout; the manual P_delta in Figure 4E/4F is primary.
- `render_figs11_panels.py` asserts the plotted n and medians against
  `S11_metric_statistics.csv`.
