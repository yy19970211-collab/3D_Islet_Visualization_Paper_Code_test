# FigS3B

## Run

From the package root (`Simplified_Code_SI`):

```powershell
python Figure_2/code/render/render_figS3B.py
```

Or run the whole figure chain: `python Figure_2/run_all.py`.

## Inputs

- `Figure_2/Sfigure_3/results/tables/overlap_correlation.xlsx (3 x 22 matrix)`
- `Figure_2/Sfigure_3/results/tables/S3B_signal_correlation_plotted_values.csv`
- `Figure_2/Sfigure_3/results/tables/S3B_signal_correlation_brackets.csv`

## Outputs

- `FigS3B.pdf`, `FigS3B.png`, `FigS3B.svg` in this folder
- `FigS3B_plot_data.xlsx` (rebuilt from the tables above by `code/build_plot_workbooks.py`; checked by `code/verify_package.py`)

## Check

- Render assertions: matrix shape (3, 22); printed values equal 2-decimal medians of the matrix; the two bracket labels are `p < 0.001`; 22 islets, 432 retained / 34 dropped z-planes.
- `python Figure_2/code/verify_package.py --set S3B`
