# FigS4B

## Run

From the package root (`Simplified_Code_SI`):

```powershell
python Figure_2/code/render/render_figS4_panels.py --only FigS4B
```

Or run the whole figure chain: `python Figure_2/run_all.py`.

## Inputs

- `Figure_2/Sfigure_4/results/tables/FigS4B_weighted_per_islet_if22.csv`
- `Figure_2/Sfigure_4/results/tables/FigS4B_weighted_boxplot_summary_if22.csv`
- `Figure_2/Sfigure_4/results/tables/FigS4B_weighted_pairwise_tests.csv`

## Outputs

- `FigS4B.pdf`, `FigS4B.png`, `FigS4B.svg` in this folder
- `FigS4B_plot_data.xlsx` (rebuilt from the tables above by `code/build_plot_workbooks.py`; checked by `code/verify_package.py`)

## Check

- Render assertions: 22 islets, 955 waves; medians/quartiles/range agree with the boxplot summary; paired t-tests recomputed in the render; the non-significant pairwise test gives P = 0.283.
- `python Figure_2/code/verify_package.py --set S4`
