# FigS4D

## Run

From the package root (`Simplified_Code_SI`):

```powershell
python Figure_2/code/render/render_figS4_panels.py --only FigS4D
```

Or run the whole figure chain: `python Figure_2/run_all.py`.

## Inputs

- `Figure_2/Sfigure_4/results/tables/FigS4_Kscore_k1to10_differences.csv`
- `Figure_2/Sfigure_4/results/tables/FigS4_Kscore_k1to10_islet_scores.csv`
- `Figure_2/Sfigure_4/results/tables/FigS4_Kscore_k1to10_statistics.csv`

## Outputs

- `FigS4D.pdf`, `FigS4D.png`, `FigS4D.svg` in this folder
- `FigS4D_plot_data.xlsx` (rebuilt from the tables above by `code/build_plot_workbooks.py`; checked by `code/verify_package.py`)

## Check

- Render assertions: 220 islet-k rows (22 islets x k = 1..10), 963 events per k; differences equal score(delta) - score(other); per-k paired t-tests recomputed in the render.
- `python Figure_2/code/verify_package.py --set S4`
