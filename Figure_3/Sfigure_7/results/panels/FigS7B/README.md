# FigS7B — wave-origin K-score, k = 5 (18 islets)

## Run

```bash
python Figure_3/Sfigure_7/code/render_figs7_panels.py
```

or the full S7 chain: `python Figure_3/Sfigure_7/run_all.py`.

## Inputs

- `Sfigure_7/results/tables/S7B_knn_islet_scores_k5.csv`
- `Sfigure_7/results/tables/S7B_knn_islet_scores_all_k.csv`
- `Sfigure_7/results/tables/S7B_knn_statistics.csv`
- `Sfigure_7/results/tables/S7B_knn_mouse_level_summary.csv`
- `Sfigure_7/results/tables/S7B_manual_primary_paired_test.csv`
- `Sfigure_7/results/tables/S7B_manual_vs_auto_correlations.csv`
- `Sfigure_7/results/tables/S7_QC_slow_oscillation_summary.csv`

## Outputs

`FigS7B.pdf`, `FigS7B.png` (300 dpi), `FigS7B.svg` and `FigS7B_plot_data.xlsx`
(this directory). The k-sweep statistics (k = 1, 3, 5, 10, 30) remain in
`S7B_knn_statistics.csv` and `S7B_knn_islet_scores_all_k.csv`; only k = 5 is
rendered.

## Check

- n = 18 islets; means 0.3053 -> 0.1383; mean change -0.1670.
- Two-sided paired t = -2.8406, df = 17, P = 0.011296; 14/18 decreased;
  Wilcoxon P = 0.008965. Panel annotation: p = 0.011.
- k sweep: paired-t P = 0.0102–0.0313 for k = 1, 3, 5, 10, 30 (all negative).
