# Sfigure_3 — FigS3B

## Run

From the package root (`Simplified_Code_SI`):

```powershell
python Figure_2/Sfigure_3/run_all.py
```

Equivalently: `python Figure_2/run_all.py --set S3B`. The shared statistical code is in `../code/` and shared inputs in `../data/`; no code or data is duplicated here.

## Inputs

- `../data/S3B/S3B_measured_intensities/` — 466 raw ROI-mean CSVs + manifest
- `../data/s3b_islet_manifest.csv` — 22-islet list defining the matrix columns

## Outputs

Tables in `Sfigure_3/results/tables/`:

- `overlap_correlation.xlsx` — 3 x 22 islet-level correlation matrix (raw-derived)
- `S3B_per_islet_correlations.csv` — labelled 3 x 22 matrix
- `S3B_raw_calculation_qc.csv` — per-islet QC
- `S3B_raw_frame_audit.csv` — per-raw-CSV z-plane audit (466 rows)
- `S3B_raw_calculation_summary.json` — raw manifest SHA-256, counts, matrix hash
- `S3B_signal_correlation_plotted_values.csv` — medians printed above boxes
- `S3B_signal_correlation_brackets.csv` — two-sided paired t-test labels

Panels:

- `results/panels/FigS3B/` — `FigS3B.pdf`, `FigS3B.png`, `FigS3B.svg`, `FigS3B_plot_data.xlsx`, `README.md`

## Check

- `python Figure_2/code/build_plot_workbooks.py --only FigS3B` rebuilds the plotting workbook(s) from `results/tables/`.
- `python Figure_2/code/verify_package.py --set S3B`
- Each render script re-asserts the table consistency (sample sizes, medians, paired t-tests, family-adjusted P values) before drawing.

Note: The raw ROI-mean CSVs are the only S3B data inputs; ImageJ image sources are not included.
