# Figure 3 — statistical reproduction

Reproduces the statistical tables and panels for Figure 3B, 3C, 3D and for
Figure S6B, S7A and S7B (in `Sfigure_6/` and `Sfigure_7/`). Non-statistical
images, schematics and videos are not included.

## Run

From this directory:

```bash
python run_all.py
```

From the package root:

```bash
python Figure_3/run_all.py
```

Requirements: Python 3.11+ with numpy, pandas, scipy, matplotlib and openpyxl
(see `../requirements.txt`; tested versions in `../requirements-tested.txt`).
The run rebuilds every table, panel and plotting workbook and needs no network
access.

`run_all.py` executes, in order: the source-table build/check, the 3B/3C/3D
result tables, `Sfigure_6/run_all.py`, `Sfigure_7/run_all.py`, the Fig3B/3C/3D
renders, and the Fig3B/3C/3D plotting workbooks.

## Inputs

Under `data/`:

- `raw_data/ablation/DTG_ablation_Interagted/<islet>/segfeature/slowse10G1.mat`,
  `slowse10Gabla.mat` and `raw_data/ablation/DTG_wave_origin_calculation/<islet>/10G_1_round_rlt.mat`,
  `10G_abla_rlt.mat` — the 72 files needed by the S7 slow-oscillation QC.

Shared manual labels (read-only, one level up):

- `../manual_labels/source/Figure_3/Islet_1_1 counting.nb` — scoring notebook for the representative 3B islet.
- `../manual_labels/source/Figure_3/manual_scoring_detail.nb`
- `../manual_labels/source/Figure_3/laser_ablation_original.xlsx`
- `../manual_labels/derived/ablation_reanalysis_source.csv`

`code/build_source_from_nb.py` rebuilds the derived source table from the two
source files and checks it against the shared derived CSV; `--out PATH` writes
the rebuilt table to another location.

Additional inputs are under `Sfigure_6/data/` and `Sfigure_7/data/`; see their
READMEs.

## Outputs

All result tables are flat CSV files.

- `results/tables/` — 19 tables for Fig3B/3C/3D (plot tables, paired tests,
  sensitivity analyses, sample manifest and wave composition).
- `results/panels/Fig3B/`, `Fig3C/`, `Fig3D/` — `<PanelID>.pdf`, `.png`,
  `.svg`, `<PanelID>_plot_data.xlsx` and `README.md`.
- `Sfigure_6/results/` — 4 S6B tables and `panels/FigS6B/`.
- `Sfigure_7/results/` — 14 S7A/S7B/QC tables and `panels/FigS7A/`, `FigS7B/`.

`Sfigure_7/work/` holds short-lived intermediate files during a run and is
removed when `Sfigure_7/run_all.py` succeeds. `build_plot_data_workbooks.py`
regenerates the six plotting workbooks from the CSV tables.

## Check

- `code/build_source_from_nb.py` reports the rebuilt source table as
  byte-identical to `../manual_labels/derived/ablation_reanalysis_source.csv`.
- `build_fig3_result_tables.py` validates the notebook against the source table
  for all 18 islets before writing anything.
- Render scripts re-check plotted values against the result tables and verify
  that their inputs are unchanged.
- Key reported values after a full run:
  - Fig3C: n = 18, 18/18 islets decreased, two-sided paired t P = 3.58e-07.
  - Fig3D: n = 15, 13/15 increased, two-sided paired t P = 0.00198.
  - FigS7B (k = 5): n = 18, 14/18 decreased, two-sided paired t P = 0.01130.
  - S7 slow-oscillation QC: 109 records removed (47 pre, 62 post; 14 islets).
