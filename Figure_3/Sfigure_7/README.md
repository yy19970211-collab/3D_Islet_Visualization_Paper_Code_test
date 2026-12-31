# Figure S7 — statistical reproduction

Reproduces the FigS7A per-islet WIS panel tables/panel and the FigS7B K-score
tables/panel, including the slow-oscillation QC accounting.

## Run

From this directory:

```bash
python run_all.py
```

From the package root:

```bash
python Figure_3/Sfigure_7/run_all.py
```

`run_all.py` runs the K-score, manual-vs-automated and slow-oscillation QC
generators, builds the S7 result tables and S7A panel tables, renders FigS7A
and FigS7B, writes their plotting workbooks, and removes the `work/`
intermediate directory on success. If the Figure 3C per-islet table used for the
S7A cross-check is absent, the Figure 3 result-table builder is run first.

## Inputs

- `data/machine/data/Islet_*/` — 18 machine records: `position.mat`, `cells.mat`,
  `10G_1_round_rlt.mat`, `10G_abla_rlt.mat`, `10G_1_round_all_ori.mat`,
  `10G_abla_all_ori.mat`.
- `data/machine/geometry/ablation.csv` — per-islet z step (`z_step_um`).
- `../data/raw_data/ablation/DTG_ablation_Interagted/<islet>/segfeature/slowse10G1.mat`,
  `slowse10Gabla.mat` and `../data/raw_data/ablation/DTG_wave_origin_calculation/<islet>/10G_1_round_rlt.mat`,
  `10G_abla_rlt.mat` — 72 raw files used only for the slow-oscillation QC table.
- Shared manual labels (read-only): `../../manual_labels/source/Figure_3/manual_scoring_detail.nb`,
  `../../manual_labels/source/Figure_3/laser_ablation_original.xlsx` and
  `../../manual_labels/derived/ablation_reanalysis_source.csv`.
- `../results/tables/3C_targeted_site_per_islet.csv` — cross-check for the S7A target fractions.

## Outputs

`results/tables/` (flat CSV):

- S7A: `S7A_WIS_complete_panels.csv` (93 rows), `S7A_panel_to_islet.csv` (18 rows).
- S7B: `S7B_knn_islet_scores_all_k.csv` (90 rows), `S7B_knn_islet_scores_k5.csv` (18),
  `S7B_manual_vs_auto_per_islet.csv` (18), `S7B_knn_statistics.csv` (5 k values),
  `S7B_knn_mouse_level_per_mouse.csv` (10), `S7B_knn_mouse_level_summary.csv` (1),
  `S7B_manual_primary_paired_test.csv` (1), `S7B_manual_vs_auto_correlations.csv` (3),
  `S7B_wave_counts_manual_vs_auto.csv` (18).
- QC: `S7_QC_removed_slow_oscillations.csv` (109), `S7_QC_slow_oscillation_summary.csv` (3),
  `S7_QC_wave_accounting.csv` (7).

`results/panels/`:

- `FigS7A/` — `FigS7A.pdf`, `.png` (300 dpi), `.svg`, `FigS7A_plot_data.xlsx`, `README.md`.
- `FigS7B/` — `FigS7B.pdf`, `.png` (300 dpi), `.svg`, `FigS7B_plot_data.xlsx`, `README.md`.

## Code

- `fig3_knn_scores.py` — radial-shell-matched kNN K-score (k = 1, 3, 5, 10, 30).
- `fig3_manual_vs_auto.py` — manual summary-table fraction vs K-score per islet.
- `build_slow_qc.py` — reconstructs the slow-oscillation QC table and cross-checks
  the machine records; it never rewrites the rlt/all_ori inputs.
- `S7_build_result_tables.py` — authoritative S7A/S7B/QC result tables.
- `figS6_WIS_complete_panels.py` — S7A per-islet WIS panel tables.
- `render_figs7_panels.py` — renders FigS7A and FigS7B.
- `work/` — intermediates (`fig3_knn_islet_scores.csv`, `fig3_knn_statistics.csv`,
  `fig3_manual_vs_auto.csv`, `fig3_removed_slow_oscillations.csv`); removed after
  a successful `run_all.py`.

## Check

- S7B, k = 5: n = 18, 14/18 decreased, paired t = -2.840610, P = 0.011296.
- Manual summary-table paired test: n = 18, 18/18 down, P = 3.29e-07.
- K-sweep: paired-t P = 0.0102–0.0313 across k = 1, 3, 5, 10, 30.
- Slow-oscillation QC: 109 records removed (47 pre, 62 post; 14 islets);
  annotated rows 1568, fast waves 1373, no-wave records 86.
- S7A: 18 panels, 93 islet x site rows; before/after fractions sum to 1 per
  islet and target fractions match the Figure 3C table; descriptive only.
- `render_figs7_panels.py` asserts plotted values and target counts against the
  result tables and verifies that its inputs are unchanged.
