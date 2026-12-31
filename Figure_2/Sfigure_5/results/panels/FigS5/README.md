# FigS5

## Run

From the package root (`Simplified_Code_SI`):

```powershell
python Figure_2/code/render/render_figS5.py
```

Or run the whole figure chain: `python Figure_2/run_all.py`.

## Inputs

- `Figure_2/Sfigure_5/results/tables/FigS5_weighted_per_islet_all40.csv`
- `Figure_2/Sfigure_5/results/tables/FigS5_weighted_boxplot_summary_all40.csv`
- `Figure_2/Sfigure_5/results/tables/FigS5_weighted_pairwise_tests.csv`
- `Figure_2/Sfigure_5/results/tables/FigS5_family_check.csv`
- `Figure_2/Sfigure_5/results/tables/FigS5_weighted_additivity_check.csv`
- `Figure_2/results/tables/Fig2C_weighted_boxplot_summary_all40.csv`

## Outputs

- `FigS5.pdf`, `FigS5.png`, `FigS5.svg` in this folder
- `FigS5_plot_data.xlsx` (rebuilt from the tables above by `code/build_plot_workbooks.py`; checked by `code/verify_package.py`)

## Check

- Render assertions: 40 islets, 1572 waves; per-islet four categories sum to 100 %; medians/quartiles/range agree with the summary; pairwise t-tests agree with the Holm6 family check; the two additive category medians equal the corresponding Fig2C medians.
- `python Figure_2/code/verify_package.py --set S5`
