# Sfigure_9 — FigS9 (GCG per-islet initiation-site probabilities)

## Run

From the `Simplified_Code_SI` root:

```powershell
python Figure_4/Sfigure_9/run_all.py
```

or the two steps separately:

```powershell
python Figure_4/Sfigure_9/code/fig4_per_islet_probabilities.py
python Figure_4/Sfigure_9/code/render_figs9.py
```

## Inputs

Shared manual-label tables in `manual_labels/derived/` (read-only):
`wave_events.csv`, `site_identity.csv`, `fig4_islet_summary.csv`,
`fig4_statistics.csv`.

Weighting: each classifiable wave with simultaneous origins {s1,…,sk} gives
each origin site a 1/k share; a site's probability is its summed share divided
by the number of classifiable waves, so per-condition probabilities sum to 1.
Delta-associated sites (`is_delta = 1`) sum to the Figure 4E/4F P_delta.

## Outputs

- `results/tables/`: `S9_GCG_per_islet_site_probabilities.csv`,
  `S9_GCG_per_islet_delta_occupancy.csv`, `S9_GCG_consistency_summary.csv`,
  `S9_GCG_delta_occupancy_statistics.csv`.
- `results/panels/FigS9/`: `FigS9.pdf/.png/.svg`, `FigS9_plot_data.xlsx`
  (sheets: README, `site_probabilities_by_islet`, `delta_occupancy_by_islet`,
  `annotation_values`) and `README.md`.

## Check

- 23 GCG islets; 120 islet-site rows; per-islet probability sums equal
  1 within 1e-6 in both conditions; `status = PASS`.
- Delta-associated occupancy reproduces Fig4E: median 71.25% → 84.29%
  (18 up / 4 down / 1 same); paired t P = 0.0338, Wilcoxon P = 0.0186.
- The script cross-checks the islet-level result against
  `manual_labels/derived/fig4_statistics.csv` (`islet_primary`) and exits
  non-zero on mismatch.
- S9 is descriptive; the formal test across islets is Figure 4E and is not replotted.
