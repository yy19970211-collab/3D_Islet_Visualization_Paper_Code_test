# Figure 4 — statistics and panels

This folder reruns the Figure 4 statistics and renders every Figure 4 statistical
panel: **Fig4D, Fig4E, Fig4F** (main) and **FigS8C, FigS8D, FigS8E, FigS9, FigS10,
FigS11A, FigS11B** (supplementary), plus **Fig4C**, which is rendered by the S8
pipeline and stored in `results/panels/Fig4C/`.

## Run

Run from the `Simplified_Code_SI` root:

```powershell
python Figure_4/run_all.py
```

This runs all Python table scripts and panel renderers, and runs the S8 / Fig4C
pipeline including the Mathematica wavelet step. Options:

```powershell
python Figure_4/run_all.py --reuse-wavelet
python Figure_4/run_all.py --wolfram "C:/Program Files/Wolfram Research/Mathematica/13.2/wolfram.exe"
```

- `--reuse-wavelet` reuses existing `Sfigure_8/work/*/burst_all.csv` and skips
  Mathematica (requires a preceding full run).
- `--wolfram` points to a non-default `wolfram.exe` / `wolframscript.exe`
  (also settable with the `WOLFRAM_EXE` environment variable).

Individual entries:

| Entry | Scope |
|---|---|
| `python Figure_4/code/fig4_drug_analysis.py` | 4E/F primary tables |
| `python Figure_4/code/fig4_robustness.py` | 4E/F robustness tables |
| `python Figure_4/code/4D/analysis/plot_islet_1_3_frequency.py` | 4D frequency tables |
| `python Figure_4/code/4D/fig4D_manual_labels.py` | 4D label cross-check + summary |
| `python Figure_4/code/render_fig4_panels.py` | Fig4D/E/F panels + workbooks |
| `python Figure_4/Sfigure_9/run_all.py` | S9 tables + FigS9 |
| `python Figure_4/Sfigure_10/run_all.py` | S10 tables + FigS10 |
| `python Figure_4/Sfigure_11/run_all.py` | S11 tables + FigS11A/B |
| `python Figure_4/Sfigure_8/run_all.py [--reuse-wavelet] [--wolfram ...]` | S8 tables + Fig4C + FigS8C/D/E |

Requirements: Python 3.12 with `numpy`, `scipy`, `pandas`, `matplotlib`,
`openpyxl`, `Pillow` (see `requirements.txt` at the package root); S8/Fig4C also
needs Mathematica 13.2 (or Wolfram Engine) with `GaborWavelet`.

## Inputs (read-only)

- Shared manual-label tables in `manual_labels/derived/`:
  `wave_events.csv`, `site_identity.csv`, `fig4_islet_summary.csv`,
  `fig4_statistics.csv`, `fig4_scored_events.csv`, `fig4_excluded_islets.csv`,
  `fig4_sample_manifest.csv`, `CYN_manual.csv`, `GCG_manual.csv`,
  `fig4D_manual_origin_labels.csv`.
- 4D source files in `manual_labels/source/Figure_4/`:
  `Islet_1_3.nb` (site-frequency lists), `Figure_4_GCG_mannually_labelled.xlsx`
  (manual origin labels).
- `Figure_4/data/4E_4F_S9_S10_S11/data/{GCG,CYN}/`: shared S11 inputs
  (`<islet>.npz`, 39 islets) and cohort manifests (`manifest.csv`).
- `Figure_4/data/S11_check/fig4_supp_metric_statistics.csv`: internal check table
  for the S11 metric-statistics cross-check.
- `Figure_4/Sfigure_8/data/{100nM_GCG,100nM_CYN,1uM_GCG}/delta_calcium.mat`:
  S8 / Fig4C inputs.

No manual-label table is copied into this folder.

## Outputs

```text
Figure_4/
├─ results/
│  ├─ tables/                     17 flat CSVs (4D, 4E/F; see below)
│  └─ panels/
│     ├─ Fig4C/  Fig4C.pdf/.png/.svg  + Fig4C_plot_data.xlsx  + README.md
│     ├─ Fig4D/  ...              ├─ Fig4E/ ...              └─ Fig4F/ ...
├─ Sfigure_8/
│  ├─ results/tables/             8 S8 CSVs
│  ├─ results/panels/FigS8C, FigS8D, FigS8E/   panels + workbooks + README
│  └─ work/                       run-time wavelet intermediates (not shipped)
├─ Sfigure_9/results/{tables,panels/FigS9}/
├─ Sfigure_10/results/{tables,panels/FigS10}/
└─ Sfigure_11/results/{tables,panels/FigS11A, FigS11B}/
```

- Every panel folder contains `<PanelID>.pdf`, `<PanelID>.png`,
  `<PanelID>.svg`, `<PanelID>_plot_data.xlsx` and a short `README.md`.
- `Fig4C` panel lives in `results/panels/Fig4C/` (single location). Its
  statistics and inputs are the S8 tables in `Sfigure_8/results/tables/`: the
  100 nM GCG primary cell table and `S8_primary_statistics.csv`.
- `Sfigure_8/results/panels/` holds FigS8C, FigS8D, FigS8E.

`Figure_4/results/tables/` holds 17 tables, including `fig4D_Islet_1_3_frequency.csv`,
`fig4D_Islet_1_3_summary.csv`, `fig4D_manual_origin_summary.csv`,
`fig4E_F_manual_per_islet.csv`, `fig4E_F_manual_statistics.csv`,
`fig4E_F_manual_sample_manifest.csv`,
`fig4E_F_manual_excluded_islets.csv`, `fig4E_F_manual_metric_sensitivity.csv`,
`fig4E_F_manual_origin_categories.csv`, `fig4E_F_manual_cohort_summary.csv`,
`fig4E_F_manual_baseline_balance.csv`, `fig4E_F_manual_baseline_metric_summary.csv`,
`fig4E_F_manual_baseline_change_correlations.csv`, `fig4E_F_manual_headroom.csv`,
`fig4E_F_manual_baseline_adjusted.csv`, `fig4E_F_manual_drug_difference.csv`.

## Check

- **Fig4D**: 55 classifiable 10G waves (+3 round) and 60 classifiable 10G+GCG
  waves (+1 round); delta-associated origin share 60.30% → 97.50%
  (descriptive, no test).
- **Fig4E**: n = 23 GCG islets; median 71.25% → 84.29%; paired t
  P = 0.0338, Wilcoxon P = 0.0186. **Fig4F**: n = 16 CYN islets;
  median 78.76% → 94.42%; paired t P = 0.0214, Wilcoxon P = 0.0250.
- **Fig4C / FigS8C**: n = 203 paired cells; median period 0.9083 → 0.6833 min
  (Δ = −0.1333 min, −18.75%); Wilcoxon P = 1.659e-07, paired t P = 1.692e-04.
- **FigS8D**: n = 129; Δ = +0.025 min (+2.38%); Wilcoxon P = 0.3768.
  **FigS8E**: n = 286; Δ = −0.1833 min (−22.70%); Wilcoxon P = 3.099e-16.
  Inclusion counts: GCG 231→206→203; CYN 146→131→129; 1 µM GCG 290→290→286.
- **FigS9**: 23 islets, 120 islet-site rows; probabilities sum to 1 per
  condition; consistency status PASS; delta occupancy 71.25% → 84.29% matches
  Fig4E. **FigS10**: 16 islets, 84 rows; PASS; 78.76% → 94.42% matches Fig4F.
- **FigS11A**: K-score median 0.2834 → 0.3927 (GCG, paired t P = 0.1252) and
  0.3457 → 0.3020 (CYN, P = 0.4415). **FigS11B**: P_ori_auto median
  0.8286 → 0.8421 (GCG, P = 0.0539) and 0.8402 → 0.9221 (CYN, P = 0.2954).
  39 islets, 1438 GCG + 1836 CYN waves.
- Each script keeps its internal cross-checks (scored-event and per-islet
  intermediates, 4D label counts, S9/S10 occupancy against `fig4_statistics.csv`,
   S11 metric statistics against the internal check table) and exits non-zero on
  mismatch.
- Rendering is deterministic in content: repeated runs reproduce PNG bytes
  exactly; PDF/SVG differ only in embedded creation date/object ids.
- `Sfigure_8/work/` is created by the S8 run (see `Sfigure_8/README.md`); delete
  it before shipping if `--reuse-wavelet` is not needed.
