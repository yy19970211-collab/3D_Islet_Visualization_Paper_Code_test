# Fig4D — initiation-region occupancy, representative Islet_1_3

## Run

From the `Simplified_Code_SI` root:

```powershell
python Figure_4/run_all.py
```

or `python Figure_4/code/render_fig4_panels.py` after the 4D table scripts
(`code/4D/analysis/plot_islet_1_3_frequency.py`, `code/4D/fig4D_manual_labels.py`).

## Inputs

- `Figure_4/results/tables/fig4D_Islet_1_3_frequency.csv` — per-site wave fractions
  for 10G and 10G+GCG.
- `Figure_4/results/tables/fig4D_Islet_1_3_summary.csv` — classifiable/round/
  multi-origin counts and delta-associated share.
- Source labels (read-only, not copied here):
  `manual_labels/source/Figure_4/Islet_1_3.nb` and
  `manual_labels/derived/fig4D_manual_origin_labels.csv`.

## Outputs (this folder)

- `Fig4D.pdf`, `Fig4D.png`, `Fig4D.svg`.
- `Fig4D_plot_data.xlsx` — sheets: README, `site_frequency`, `annotation_values`.

## Check

- 10G: 55 classifiable waves + 3 round events (excluded from the denominator);
  10G+GCG: 60 classifiable + 1 round event.
- Delta-associated origin share (sites 2 and 3): 60.30% → 97.50%
  (+37.20 pp). Representative islet only; descriptive, no inferential test.
- `code/4D/fig4D_manual_labels.py` verifies the 1/k-weighted label counts
  against the frequency table (max difference 0) and the parsed labels against
  the shared derived label table.
