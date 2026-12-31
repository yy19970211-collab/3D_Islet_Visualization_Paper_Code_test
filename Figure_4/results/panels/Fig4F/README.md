# Fig4F — δ-associated WI-region occupancy, CYN (paired)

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

- `Fig4F.pdf`, `Fig4F.png`, `Fig4F.svg`.
- `Fig4F_plot_data.xlsx` — sheets: README, `per_islet_paired` (16 islets),
  `annotation_values`, and the per-stratum summary sheet (see the workbook's
  README sheet for the full sheet guide).

## Check

- n = 16 CYN islets (17 recorded; M4-I2 excluded because it has 4
  classifiable drug waves, below the ≥5-wave rule).
- Median 10G = 78.76%, median 10G+CYN = 94.42% (+5.93 pp); 11 up / 5 down.
  Paired t-test P = 0.0214; Wilcoxon P = 0.0250.
- `fig4_drug_analysis.py` cross-checks the scored events and per-islet fractions
  against the shared derived intermediates (max difference 0).
