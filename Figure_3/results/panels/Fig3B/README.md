# Fig3B — initiation-region occupancy (representative islet)

## Run

```bash
python Figure_3/code/render_fig3_panels.py
```

or the full figure chain: `python Figure_3/run_all.py`.

## Inputs

- `Figure_3/results/tables/3B_WIS_site_fractions.csv`
- `Figure_3/results/tables/3B_WIS_grouped_fractions.csv`
- `Figure_3/results/tables/3B_representative_islet_summary.csv`

## Outputs

`Fig3B.pdf`, `Fig3B.png` (300 dpi), `Fig3B.svg` and `Fig3B_plot_data.xlsx`
(this directory).

## Check

- Islet_1_1: 101 waves before and 94 after; 6 initiation regions.
- Site 1 fraction 0.8911 -> 0.0000; category fractions: targeted 0.8911 -> 0.0000,
  pre-existing 0.1089 -> 0.5372, newly emerged 0.0000 -> 0.4628.
- Single-islet descriptive panel; no inferential test.
