# FigS7A — per-islet WIS before/after panels (18 islets)

## Run

```bash
python Figure_3/Sfigure_7/code/render_figs7_panels.py
```

or the full S7 chain: `python Figure_3/Sfigure_7/run_all.py`.

## Inputs

- `Sfigure_7/results/tables/S7A_WIS_complete_panels.csv`
- `Sfigure_7/results/tables/S7A_panel_to_islet.csv`
- `Figure_3/results/tables/3C_targeted_site_per_islet.csv` (target-fraction cross-check)

## Outputs

`FigS7A.pdf`, `FigS7A.png` (300 dpi), `FigS7A.svg` and `FigS7A_plot_data.xlsx`
(this directory).

## Check

- 18 panels, 93 islet x site rows; panel 1 = Islet_1_1, panel 18 = Islet_12_2.
- Each islet's before and after fractions sum to 1; target-site fractions match
  the Figure 3C per-islet table exactly.
- Before/after waves in the 18-islet scoring table: 788 / 616.
- Descriptive per-islet distributions; no inferential test in this panel.
