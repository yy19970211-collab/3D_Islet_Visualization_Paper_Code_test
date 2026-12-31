# Fig2D

## Run

From the package root (`Simplified_Code_SI`):

```powershell
python Figure_2/code/render/render_fig2_panels.py --only Fig2D
```

Or run the whole figure chain: `python Figure_2/run_all.py`.

## Inputs

- `Figure_2/results/tables/Fig2D_Kscore_k5_islet_scores.csv`
- `Figure_2/results/tables/Fig2D_Kscore_k5_statistics.csv`
- `Figure_2/results/tables/Fig2D_family_check.csv`

## Outputs

- `Fig2D.pdf`, `Fig2D.png`, `Fig2D.svg` in this folder
- `Fig2D_plot_data.xlsx` (rebuilt from the tables above by `code/build_plot_workbooks.py`; checked by `code/verify_package.py`)

## Check

- Render assertions: 22 islets, 963 fast-only events; medians/means agree with the k = 5 statistics; raw paired t-tests agree with the family check; Holm (m = 3) P values are 1.42e-04, 1.54e-03 and 1.96e-02.
- `python Figure_2/code/verify_package.py --set main`
