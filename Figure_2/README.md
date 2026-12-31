# Figure 2 — statistics reproduction package

This folder reproduces the quantitative panels of Figure 2 and the accompanying
supplementary figures S3B, S4B/D and S5: statistical tables, plotting data and
single-panel rendered figures. Non-statistical image/schematic assets are not
part of this package.

## Requirements

Python 3.12 with `numpy`, `pandas`, `scipy`, `matplotlib`, `openpyxl`
(see `../requirements.txt`). Arial is used for rendering; on Windows it is
available by default.

## Run

From the package root (`Simplified_Code_SI`):

```powershell
python Figure_2/run_all.py
```

This runs every step below in order, re-renders the six statistical panels and
ends with `code/verify_package.py`. Runtime is well under a minute.

Single steps (from the package root):

```powershell
python Figure_2/code/recompute_weighted_manual_metrics.py
python Figure_2/code/2D/fig2_radial_analysis.py
python Figure_2/code/2D/build_fig2_fast_input_manifest.py
python Figure_2/code/S3B/recompute_S3B_from_raw.py
python Figure_2/code/build_supporting_tables.py        # --only k|s3
python Figure_2/code/build_family_checks.py
python Figure_2/code/build_plot_workbooks.py           # --only Fig2C ...
python Figure_2/code/render/render_fig2_panels.py      # --only Fig2C|Fig2D
python Figure_2/code/render/render_figS3B.py
python Figure_2/code/render/render_figS4_panels.py     # --only FigS4B|FigS4D
python Figure_2/code/render/render_figS5.py
python Figure_2/code/verify_package.py
```

Supplementary-figure entry points (wrappers around the shared chain):
`python Figure_2/Sfigure_3/run_all.py` (S3B), `python Figure_2/Sfigure_4/run_all.py`
(S4B/D), `python Figure_2/Sfigure_5/run_all.py` (S5). `run_all.py --set main`
runs only Fig2C/Fig2D and their upstream tables.

## Inputs

- Shared manual annotation tables (read-only, outside this folder):
  `../manual_labels/derived/wave_events.csv`, `../manual_labels/derived/site_identity.csv`.
- `data/2C/if22_islet_mapping.csv` — mapping used by the weighted tables.
- `data/Figure_2D/data/` — 22 islets x 5 K-score inputs (`posi.mat`,
  `wave_origins_rlt.mat`, `delta_cells.csv`, `alpha_cells.csv`, `frc_cells.csv`;
  110 files).
- `data/raw_data/<raw_dir>/save result/{10G_1_round_rlt.mat,slow_seg.mat}` — the
  minimal raw-wave input for the fast-input manifest (42 files; 20 of the 22
  islets ship a `slow_seg.mat`; Islet_1_3 and Islet_4_1 do not).
- `data/2D/z_step_um.csv` — z-spacing metadata attached to the sample manifest.
- `data/s3b_islet_manifest.csv` — 22-islet list used by the S3B QC checks.
- `data/S3B/S3B_measured_intensities/` — 466 per-z-plane ROI-mean CSVs plus
  `S3B_measured_intensities_manifest.csv` (bytes and SHA-256 verified on read).
- `../raw_to_WI/islet_manifest.csv` — shared manifest listing the 22 islets and
  their `raw_dir`.
- No plotting-workbook input is needed: `*/results/panels/<PanelID>/<PanelID>_plot_data.xlsx`
  is regenerated from `results/tables/` by `code/build_plot_workbooks.py`.

## Outputs

Statistical tables are flat in four directories:

- `Figure_2/results/tables/` — Fig2C and Fig2D tables, plus the radial K-score
  and fast-input manifest intermediates (`fig2_radial_*.csv`: all-k scores,
  statistics, k = 5 summary, sample manifest, self-kept k = 5 sensitivity and
  the fast-input manifest).
- `Figure_2/Sfigure_3/results/tables/` — S3B raw-derived 3 x 22 matrix, QC
  tables and plotted values/brackets.
- `Figure_2/Sfigure_4/results/tables/` — FigS4B weighted tables and FigS4D
  k = 1..10 tables.
- `Figure_2/Sfigure_5/results/tables/` — FigS5 weighted tables, family check and
  additivity check.

Panels are written to `results/panels/<PanelID>/` (or
`Sfigure_<n>/results/panels/<PanelID>/`): `<PanelID>.pdf`, `.png` (300 dpi),
`.svg`, `<PanelID>_plot_data.xlsx` and a short `README.md`. There is no
`*_statistics.xlsx` and no multi-panel composite.

## Statistical chain

1. `recompute_weighted_manual_metrics.py` — weighted 1/n origin-weight metrics
   for Fig2C (40 islets), FigS4B (22 islets) and FigS5 (four categories) from
   the shared manual tables.
2. `2D/fig2_radial_analysis.py` — radial-reference K-score (k = 1..10, 30;
   self-distance excluded; k = 5 self-kept sensitivity).
3. `2D/build_fig2_fast_input_manifest.py` — rebuilds the fast-only input manifest
   from the minimal raw data and the canonical K-score inputs.
4. `S3B/recompute_S3B_from_raw.py` — 466 raw ROI-mean CSVs -> 3 x 22 correlation
   matrix (whole z-plane dropped when any channel has NaN; 432 used / 34 dropped).
5. `build_supporting_tables.py` — Fig2D/S4D K-score tables and S3B plotted
   values/brackets (two-sided paired t-tests).
6. `build_family_checks.py` — Holm family checks: Fig2C m = 3, Fig2D m = 3,
   FigS5 m = 6.
7. `build_plot_workbooks.py` — rebuilds the six `*_plot_data.xlsx` plotting
   workbooks from the tables (data sheets, derived label/bracket annotation
   sheets, and a short README sheet).
8. Render scripts under `code/render/` (single-panel PDF/PNG/SVG).
9. `verify_package.py` — file inventory, key values, workbook/table and
    annotation/table consistency, input counts.

Key values (all recomputed by this package): Fig2C medians 76.75 / 28.09 /
18.82 %; Fig2D medians 0.3679 / 0.3076 / 0.2080; FigS4B medians 75.38 / 27.11 /
21.11 %; FigS5 medians 46.07 / 0.00 / 23.62 / 18.82 %; FigS3B medians 0.81 /
0.24 / 0.32.

## Check

```powershell
python Figure_2/code/verify_package.py
```

The verifier prints one line per checked table group/workbook and fails if any
expected file is missing, any key value differs, or a plotting workbook no
longer agrees numerically with the recomputed tables.
