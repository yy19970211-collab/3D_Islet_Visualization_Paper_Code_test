# FigS10 — per-islet initiation-site distribution, CYN

## Run

From the `Simplified_Code_SI` root:

```powershell
python Figure_4/Sfigure_10/run_all.py
```

or `python Figure_4/Sfigure_10/code/render_figs10.py` after
`code/fig4_per_islet_probabilities.py`.

## Inputs

- `Figure_4/Sfigure_10/results/tables/S10_CYN_per_islet_site_probabilities.csv`
- `Figure_4/Sfigure_10/results/tables/S10_CYN_per_islet_delta_occupancy.csv`
- `Figure_4/Sfigure_10/results/tables/S10_CYN_delta_occupancy_statistics.csv`

## Outputs (this folder)

- `FigS10.pdf`, `FigS10.png`, `FigS10.svg`.
- `FigS10_plot_data.xlsx` — sheets: README, `site_probabilities_by_islet`,
  `delta_occupancy_by_islet`, `annotation_values`.

## Check

- 16 CYN islets (17 recorded; M4-I2 excluded, 4 drug waves < 5); 84 islet-site
  rows; per-condition site probabilities sum to 1 within 1e-6 for every islet.
- Delta-associated occupancy: median 78.76% → 94.42% (11 up / 5 down);
  paired t P = 0.0214, Wilcoxon P = 0.0250; matches Figure 4F.
- Descriptive panel; the formal test across islets is Figure 4F.
