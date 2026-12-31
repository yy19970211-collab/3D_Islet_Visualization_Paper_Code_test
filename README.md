# Statistical reproduction package

Code and processed data for reproducing the statistics and statistical panels reported in:

**Spatial organization of endocrine cells contributes to the pattern of collective calcium activity in pancreatic islets**

This is a statistical-reproduction release. It starts from provided processed data and manual annotations. Raw microscopy images, segmentation and the image-processing workflow are outside this package.

## Contents

| Path | Contents |
|---|---|
| `Figure_1/` | Fig. 1C–E and Fig. S2 statistics and panels |
| `Figure_2/` | Fig. 2C, 2D, S3B, S4B, S4D and S5 statistics and panels |
| `Figure_3/` | Fig. 3B–D, S6B, S7A and S7B statistics and panels |
| `Figure_4/` | Fig. 4C–F, S8C–E, S9, S10, S11A and S11B statistics and panels |
| `manual_labels/` | Source manual annotation files and the tables derived from them |
| `raw_to_WI/` | Wave-origin extraction scripts, manifests and smoke test |
| `rerun_WIs_smoke/` | Bundled three-islet smoke-test outputs |

Each main or supplementary figure directory has a `README.md`, a `run_all.py`, and
`results/`; shared code and data live at the main figure or package level to avoid
duplication. Statistical tables are in `results/tables/`; each statistical panel is
in `results/panels/<PanelID>/` with its PDF/PNG/SVG renders and plotting workbook
`<PanelID>_plot_data.xlsx`.

## Requirements

Python 3.11 or newer:

```bash
python -m pip install -r requirements.txt
```

The wavelet step for Fig. 4C / S8C–E requires Mathematica 13.2 (`wolfram.exe` or
`wolframscript.exe`); see `Figure_4/Sfigure_8/README.md`.

## Run

From the package root:

```bash
python run_all.py
```

Run one figure independently:

```bash
python Figure_1/run_all.py
python Figure_2/run_all.py
python Figure_3/run_all.py
python Figure_4/run_all.py
```

The WI smoke-test outputs can be checked without re-running the extraction:

```bash
python raw_to_WI/compare_WIs.py --smoke --expected-only
```

See each figure README for its exact inputs, outputs and checks.

## Licence and citation

Code is released under the MIT License (`LICENSE`); data tables, rendered panels
and documentation are released under CC BY 4.0 (`DATA_LICENSE.md`). Citation
metadata is in `CITATION.cff`.
