# FigS6B — normalised calcium traces (one recording)

## Run

```bash
python Figure_3/Sfigure_6/code/render_figs6_panels.py
```

or the full S6 chain: `python Figure_3/Sfigure_6/run_all.py`.

## Inputs

- `Sfigure_6/results/tables/S6B_calcium_traces_normalized.csv`
- `Sfigure_6/results/tables/S6B_calcium_trace_summary.csv`
- `Sfigure_6/results/tables/S6B_ablation_dynamics_summary.csv`
- `Sfigure_6/data/S5/data/calcium dynamics/Results_before.csv`
- `Sfigure_6/data/S5/data/calcium dynamics/Results_after.csv`

## Outputs

`FigS6B.pdf`, `FigS6B.png` (300 dpi), `FigS6B.svg` and `FigS6B_plot_data.xlsx`
(this directory).

## Check

- 1800 plotted frames x 8 columns (frame, time_sec, six traces); raw input
  2100 frames before and 1800 frames after, three ROIs per phase.
- Normalisation is min-max over all three ROI columns jointly per phase, using
  the full raw series; the renderer re-derives it from the raw tables and
  asserts identity with the plot and summary tables.
- Display offsets: delta +0, beta_1 +1, beta_2 +2.
- One representative recording; descriptive only, no inferential test.
