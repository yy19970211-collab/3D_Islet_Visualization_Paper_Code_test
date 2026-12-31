# Fig4E — δ-associated WI-region occupancy, GCG (paired)

## Run

From the `Simplified_Code_SI` root:

```powershell
python Figure_4/run_all.py
```

or `python Figure_4/code/render_fig4_panels.py` after
`code/fig4_drug_analysis.py` and `code/fig4_robustness.py`.

## Inputs

- `Figure_4/results/tables/fig4E_F_manual_per_islet.csv` — included islets.
- `Figure_4/results/tables/fig4E_F_manual_statistics.csv`.
- Derived from `manual_labels/derived/` (read-only): `wave_events.csv`,
  `site_identity.csv`, `fig4_islet_summary.csv`, `fig4_scored_events.csv`.

## Outputs (this folder)

- `Fig4E.pdf`, `Fig4E.png`, `Fig4E.svg`.
- `Fig4E_plot_data.xlsx` — sheets: README, `per_islet_paired` (23 islets),
  `annotation_values`, and the per-stratum summary sheet (see the workbook's
  README sheet for the full sheet guide).

## Check

- n = 23 GCG islets; each wave contributes 1/n origin weighting.
- Median 10G = 71.25%, median 10G+GCG = 84.29% (+7.77 pp); 18 up / 4 down /
  1 same. Paired t-test P = 0.0338; Wilcoxon P = 0.0186.
- `fig4_drug_analysis.py` cross-checks the scored events and per-islet fractions
  against the shared derived intermediates (max difference 0).
