# Fig2C

## Run

From the package root (`Simplified_Code_SI`):

```powershell
python Figure_2/code/render/render_fig2_panels.py --only Fig2C
```

Or run the whole figure chain: `python Figure_2/run_all.py`.

## Inputs

- `Figure_2/results/tables/Fig2C_weighted_per_islet_all40.csv`
- `Figure_2/results/tables/Fig2C_weighted_boxplot_summary_all40.csv`
- `Figure_2/results/tables/Fig2C_weighted_pairwise_tests.csv`
- `Figure_2/results/tables/Fig2C_family_check.csv`

## Outputs

- `Fig2C.pdf`, `Fig2C.png`, `Fig2C.svg` in this folder
- `Fig2C_plot_data.xlsx` (rebuilt from the tables above by `code/build_plot_workbooks.py`; checked by `code/verify_package.py`)

## Check

- Render assertions: 40 islets, 1572 waves; per-islet medians/quartiles/range agree with the boxplot summary; raw paired t-tests agree with the family check; the two significant brackets use Holm (m = 3).
- `python Figure_2/code/verify_package.py --set main`
