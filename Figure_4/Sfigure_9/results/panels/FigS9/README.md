# FigS9 — per-islet initiation-site distribution, GCG

## Run

From the `Simplified_Code_SI` root:

```powershell
python Figure_4/Sfigure_9/run_all.py
```

or `python Figure_4/Sfigure_9/code/render_figs9.py` after
`code/fig4_per_islet_probabilities.py`.

## Inputs

- `Figure_4/Sfigure_9/results/tables/S9_GCG_per_islet_site_probabilities.csv`
- `Figure_4/Sfigure_9/results/tables/S9_GCG_per_islet_delta_occupancy.csv`
- `Figure_4/Sfigure_9/results/tables/S9_GCG_delta_occupancy_statistics.csv`

## Outputs (this folder)

- `FigS9.pdf`, `FigS9.png`, `FigS9.svg`.
- `FigS9_plot_data.xlsx` — sheets: README, `site_probabilities_by_islet`,
  `delta_occupancy_by_islet`, `annotation_values`.

## Check

- 23 GCG islets; 120 islet-site rows; per-condition site probabilities sum to
  1 within 1e-6 for every islet.
- Delta-associated occupancy: median 71.25% → 84.29% (18 up / 4 down / 1 same);
  paired t P = 0.0338, Wilcoxon P = 0.0186; matches Figure 4E.
- Descriptive panel; the formal test across islets is Figure 4E.
