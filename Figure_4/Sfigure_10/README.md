# Sfigure_10 — FigS10 (CYN per-islet initiation-site probabilities)

## Run

From the `Simplified_Code_SI` root:

```powershell
python Figure_4/Sfigure_10/run_all.py
```

or the two steps separately:

```powershell
python Figure_4/Sfigure_10/code/fig4_per_islet_probabilities.py
python Figure_4/Sfigure_10/code/render_figs10.py
```

## Inputs

Shared manual-label tables in `manual_labels/derived/` (read-only):
`wave_events.csv`, `site_identity.csv`, `fig4_islet_summary.csv`,
`fig4_statistics.csv`.

Weighting: each classifiable wave with simultaneous origins {s1,…,sk} gives
each origin site a 1/k share; a site's probability is its summed share divided
by the number of classifiable waves, so per-condition probabilities sum to 1.
Delta-associated sites (`is_delta = 1`) sum to the Figure 4F P_delta.

## Outputs

- `results/tables/`: `S10_CYN_per_islet_site_probabilities.csv`,
  `S10_CYN_per_islet_delta_occupancy.csv`, `S10_CYN_consistency_summary.csv`,
  `S10_CYN_delta_occupancy_statistics.csv`.
- `results/panels/FigS10/`: `FigS10.pdf/.png/.svg`, `FigS10_plot_data.xlsx`
  (sheets: README, `site_probabilities_by_islet`, `delta_occupancy_by_islet`,
  `annotation_values`) and `README.md`.

## Check

- 16 CYN islets (17 recorded; M4-I2 excluded, 4 drug waves < 5);
  84 islet-site rows; per-islet probability sums equal 1 within 1e-6 in both
  conditions; `status = PASS`.
- Delta-associated occupancy reproduces Fig4F: median 78.76% → 94.42%
  (11 up / 5 down); paired t P = 0.0214, Wilcoxon P = 0.0250.
- The script cross-checks the islet-level result against
  `manual_labels/derived/fig4_statistics.csv` (`islet_primary`) and exits
  non-zero on mismatch.
- S10 is descriptive; the formal test across islets is Figure 4F and is not replotted.
