# Fig3C — paired targeted-site occupancy (18 islets)

## Run

```bash
python Figure_3/code/render_fig3_panels.py
```

or the full figure chain: `python Figure_3/run_all.py`.

## Inputs

- `Figure_3/results/tables/3C_targeted_site_per_islet.csv`
- `Figure_3/results/tables/3C_targeted_site_paired_tests.csv`
- `Figure_3/results/tables/3CD_summary_plot_table.csv`
- `Figure_3/results/tables/3CD_post_ablation_wave_composition.csv` (validation)

## Outputs

`Fig3C.pdf`, `Fig3C.png` (300 dpi), `Fig3C.svg` and `Fig3C_plot_data.xlsx`
(this directory).

## Check

- n = 18 islets; medians 46.92% -> 0.00%; means 50.86% -> 4.53%.
- Two-sided paired t = -8.0111, df = 17, P = 3.58e-07; 18/18 decreased;
  Wilcoxon P = 7.63e-06; mean change -0.4633 (95% CI -0.5853 to -0.3413).
- Panel annotation: p < 0.001.
