# Sfigure_8 — Fig4C and FigS8C–E (peak-period statistics)

This folder runs the S8 peak-period analysis from the three δ-cell-only
`delta_calcium.mat` inputs and renders **Fig4C** and **FigS8C, FigS8D, FigS8E**.

## Run

From the `Simplified_Code_SI` root:

```powershell
python Figure_4/Sfigure_8/run_all.py
python Figure_4/Sfigure_8/run_all.py --reuse-wavelet
python Figure_4/Sfigure_8/run_all.py --wolfram "C:/Program Files/Wolfram Research/Mathematica/13.2/wolfram.exe"
```

Stages, in order:

1. `run_all.py` prepares the condition inputs in `work/` and calls Mathematica.
2. `code/wavelet_fast_component.wl` extracts the fast component
   (`GaborWavelet[4]`, 16 octaves × 12 voices, octaves 1–8 retained, 100-frame
   endpoint padding) for the 10G and drug windows and writes
   `work/<condition>/burst_all.csv`.
3. `code/analyze_s8_peak.py` runs peak detection, manual-QC filtering, primary
   statistics and sensitivity checks, and writes `results/tables/`.
4. `code/render_figures.py` renders Fig4C and FigS8C–E and writes the plot-data
   workbooks.

`--reuse-wavelet` skips Mathematica and reuses existing
`work/*/burst_all.csv`; `--wolfram` (or the `WOLFRAM_EXE` environment variable)
selects the Wolfram executable. `--skip-figures` skips stage 4.

Requirements: Python 3.12 with `numpy`, `scipy`, `pandas`, `matplotlib`,
`openpyxl`, `Pillow`; **Mathematica 13.2** (or Wolfram Engine) for the wavelet
step. The default executable path is
`C:\Program Files\Wolfram Research\Mathematica\13.2\wolfram.exe`.

Analysis windows (1 frame = 1 s): 10G = frames 1201–2400, drug = frames
3001–4200. Peak settings: prominence = 0.25 × (max − min), minimum distance
20 s; sensitivity sweeps prominence 0.20/0.25/0.30 × distance 20/10/5 s.
Bootstrap seed = 20261027, 20 000 draws.

## Inputs

- `Sfigure_8/data/100nM_GCG/delta_calcium.mat` — 231 recorded δ cells
- `Sfigure_8/data/100nM_CYN/delta_calcium.mat` — 146 recorded δ cells
- `Sfigure_8/data/1uM_GCG/delta_calcium.mat` — 290 recorded δ cells

These three `.mat` matrices are the only archived data inputs; cell-level
manual QC lists are in `code/s8_config.py`.

## Outputs

- `results/tables/`:
  `S8_primary_cell_table_100nM_GCG.csv`, `S8_primary_cell_table_100nM_CYN.csv`,
  `S8_primary_cell_table_1uM_GCG.csv`, `S8_primary_cell_table_all_conditions.csv`,
  `S8_primary_statistics.csv`, `S8_inclusion_counts.csv`,
  `S8_peak_setting_sensitivity.csv`, `S8_delta_cell_sensitivity.csv`.
- `results/panels/FigS8C/`, `FigS8D/`, `FigS8E/`: each with
  `<PanelID>.pdf/.png/.svg`, `<PanelID>_plot_data.xlsx` and `README.md`.
- `Figure_4/results/panels/Fig4C/`: Fig4C panel, its workbook and README.
  This is the single location of the Fig4C panel; its statistics are the S8
  tables in this folder (`S8_primary_cell_table_100nM_GCG.csv`,
  `S8_primary_statistics.csv`, `S8_inclusion_counts.csv`).
- `work/<condition>/`: generated intermediates (`delta_calcium_clean.mat`,
  kept-cell list, `burst_all.csv`) and `work/wavelet.log`. `work/` is created at
  run time and is **not** shipped; delete it after the run if `--reuse-wavelet`
  is not needed.

Plot-data workbooks (rebuilt from the current result tables): README,
`deltaT_per_cell`, `period_by_condition_cell`, `condition_medians`,
`annotation_values`. Only the 10G and drug windows are processed, so 3G rows and
the rate-period column are not included.

## Check

- Inclusion: GCG 231 → 25 manual QC → 206 → 3 peak-dropped → **203**;
  CYN 146 → 15 → 131 → 2 → **129**; 1 µM GCG 290 → 0 → 290 → 4 → **286**.
- Primary (Wilcoxon signed-rank, median inter-peak interval):
  - 100 nM GCG / Fig4C / FigS8C: 54.5 → 41.0 s (0.91 → 0.68 min), median
    change −0.1333 min (−18.75%), P = 1.659e-07.
  - 100 nM CYN / FigS8D: 63.5 → 60.0 s, +0.025 min (+2.38%), P = 0.3768.
  - 1 µM GCG / FigS8E: 51.5 → 38.0 s, −0.1833 min (−22.70%), P = 3.099e-16.
- Sensitivity: GCG all recorded 227 cells (−14.47%, P = 1.524e-07); CYN all
  recorded 142 cells (+2.94%, P = 0.7184); CYN kept-approx 129 cells (+2.13%,
  P = 0.7940); 1 µM all recorded = primary.
- `code/render_figures.py` asserts the plotted n, median ΔT and median % change
  against the statistics table before rendering.
- Repeated runs reproduce PNG bytes exactly; PDF/SVG differ only in embedded
  creation date/object ids.
