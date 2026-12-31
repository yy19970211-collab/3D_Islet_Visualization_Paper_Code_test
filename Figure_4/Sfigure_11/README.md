# Sfigure_11 — FigS11A/B (automatic K-score and P_ori_auto readouts)

## Run

From the `Simplified_Code_SI` root:

```powershell
python Figure_4/Sfigure_11/run_all.py
```

Order: `fig4_aux_knn.py` → `fig4_supp_metric_figures.py` →
`S11_direction_summary.py` → `render_figs11_panels.py`.

## Inputs

- `Figure_4/data/4E_4F_S9_S10_S11/data/{GCG,CYN}/<islet>.npz` — 39 islets
  (23 GCG / 16 CYN). Arrays used: `posi` (cell positions), `delta` (0-based
  target-cell indices), `waves_10G`, `waves_drug` (per-wave cell-index lists).
- `Figure_4/data/4E_4F_S9_S10_S11/data/{GCG,CYN}/manifest.csv` — `islet`,
  `z_step_um` (and cohort metadata).
- `manual_labels/derived/{GCG_manual.csv, CYN_manual.csv}` — manual P_delta for
  the manual-vs-auto comparison.
- `Figure_4/data/S11_check/fig4_supp_metric_statistics.csv` — internal check
  table for the in-script cross-check.

Parameters: kNN `k = 5` for the reported panels (sweep k = 1, 3, 5, 10, 30),
20 radial shells, `B = 1000` draws, per-wave α = 0.05, seed 20260910
(`zlib.crc32` per islet/k). K-score: median over waves of
log(expected/observed local kNN distance) to the target cells. P_ori_auto:
fraction of waves significantly closer to the target cells than the
radial-matched null.

## Outputs

- `results/tables/`: `S11_aux_per_islet.csv`,
  `S11_manual_vs_auto_per_islet.csv`, `S11_aux_k_sensitivity_statistics.csv`,
  `S11_aux_alpha_sensitivity.csv`, `S11_Kscore_per_islet.csv`,
  `S11_PoriAuto_per_islet_k5.csv`, `S11_metric_statistics.csv`,
  `S11_direction_concordance_by_islet.csv`, `S11_direction_summary.csv`.
- `results/panels/FigS11A/`: `FigS11A.pdf/.png/.svg`, `FigS11A_plot_data.xlsx`
  (sheets: README, `Kscore_per_islet`, `annotation_values`,
  `direction_concordance_by_islet`, `wave_counts`) and `README.md`.
- `results/panels/FigS11B/`: `FigS11B.pdf/.png/.svg`, `FigS11B_plot_data.xlsx`
  (sheets: README, `PoriAuto_per_islet_k5`, `PoriAuto_all_k_per_islet`,
  `manual_vs_auto_per_islet`, `annotation_values`, `wave_counts`) and
  `README.md`.

## Check

- 39 islets (23 GCG / 16 CYN); slow-free waves: GCG 1438 (707 10G + 731 drug),
  CYN 1836 (824 10G + 1012 drug).
- FigS11A K-score: GCG median 0.2834 → 0.3927 (paired t P = 0.1252, Wilcoxon
  P = 0.1114); CYN median 0.3457 → 0.3020 (paired t P = 0.4415).
- FigS11B P_ori_auto: GCG median 0.8286 → 0.8421 (paired t P = 0.0539, Wilcoxon
  P = 0.0392); CYN median 0.8402 → 0.9221 (paired t P = 0.2954).
- `fig4_supp_metric_figures.py` cross-checks `S11_metric_statistics.csv`
  against the internal check table (max absolute difference 0).
- These are exploratory automatic readouts; the manual P_delta in Figure 4E/4F
  is the primary result.
