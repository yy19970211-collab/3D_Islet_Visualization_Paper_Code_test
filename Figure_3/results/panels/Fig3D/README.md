# Fig3D — paired pre-existing competitor occupancy (15 islets)

## Run

```bash
python Figure_3/code/render_fig3_panels.py
```

or the full figure chain: `python Figure_3/run_all.py`.

## Inputs

- `Figure_3/results/tables/3D_competitor_per_islet.csv`
- `Figure_3/results/tables/3D_competitor_paired_tests.csv`
- `Figure_3/results/tables/3D_closure_consistency_summary.csv` (validation)
- `Figure_3/results/tables/3CD_summary_plot_table.csv`
- `Figure_3/results/tables/3CD_post_ablation_wave_composition.csv`

## Outputs

`Fig3D.pdf`, `Fig3D.png` (300 dpi), `Fig3D.svg` and `Fig3D_plot_data.xlsx`
(this directory).

## Check

- n = 15 islets; medians 25.64% -> 54.50%; means 25.59% -> 52.07%.
- Two-sided paired t = 3.7917, df = 14, P = 0.001983; 13/15 increased;
  Wilcoxon P = 0.002014; mean change +0.2647 (95% CI 0.1150 to 0.4145).
- Panel annotation: p = 0.002.
- Closure check (not drawn on the panel): observed mean after 0.5207 vs
  closure-expected 0.5113, difference +0.0094 (95% CI -0.1173 to +0.1360),
  paired t P = 0.8763.
