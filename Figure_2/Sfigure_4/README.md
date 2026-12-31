# Sfigure_4 — FigS4B / FigS4D

## Run

From the package root (`Simplified_Code_SI`):

```powershell
python Figure_2/Sfigure_4/run_all.py
```

Equivalently: `python Figure_2/run_all.py --set S4`. The shared statistical code is in `../code/` and shared inputs in `../data/`; no code or data is duplicated here.

## Inputs

- `../manual_labels/derived/wave_events.csv`, `../manual_labels/derived/site_identity.csv` (FigS4B)
- `../data/2C/if22_islet_mapping.csv` (FigS4B 22-islet subset)
- `../data/Figure_2D/data/` — 22 islets x 5 K-score inputs (FigS4D)

## Outputs

Tables in `Sfigure_4/results/tables/`:

- FigS4B weighted tables in `Sfigure_4/results/tables/`: per-islet values, boxplot summary, group summary, pairwise tests and the associated weighted tests/values tables
- `FigS4_Kscore_k1to10_islet_scores.csv`, `FigS4_Kscore_k1to10_differences.csv`, `FigS4_Kscore_sample_manifest.csv`, `FigS4_Kscore_k1to10_statistics.csv`, `FigS4_Kscore_k5_statistics.csv`, `FigS4_Kscore_self_kept_k5_statistics.csv`

Panels:

- `results/panels/FigS4B/` — `FigS4B.pdf`, `FigS4B.png`, `FigS4B.svg`, `FigS4B_plot_data.xlsx`, `README.md`
- `results/panels/FigS4D/` — `FigS4D.pdf`, `FigS4D.png`, `FigS4D.svg`, `FigS4D_plot_data.xlsx`, `README.md`

## Check

- `python Figure_2/code/build_plot_workbooks.py --only FigS4B FigS4D` rebuilds the plotting workbook(s) from `results/tables/`.
- `python Figure_2/code/verify_package.py --set S4`
- Each render script re-asserts the table consistency (sample sizes, medians, paired t-tests, family-adjusted P values) before drawing.
