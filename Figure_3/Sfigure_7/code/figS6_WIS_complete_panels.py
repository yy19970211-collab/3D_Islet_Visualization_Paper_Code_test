"""Figure S7A — build the per-islet WIS before/after panel tables.

Reuses the shared notebook parser (``Figure_3/code/fig3_notebook.py``) so the
numbers are identical to the Figure 3C/3D source tables and to
``S7_build_result_tables.py``.

- Cohort: the 18-islet pre-screening cohort, in source order
  (Islet_1_1, 2_6, 3_1, 3_2, 3_3, 4_1, 4_2, 5_1, 5_2, 6_1, 6_2, 7_2,
  10_1, 10_2, 10_4, 11_1, 12_1, 12_2).  All 18 islets enter the analysis.
- Panels are labelled 1..18 in source order; the final 4x5 panel layout is
  rendered by ``Sfigure_7/code/render_figs7_panels.py`` from these tables.

Outputs (flat tables, identical to the S7A tables written by
``S7_build_result_tables.py``):
  results/tables/S7A_WIS_complete_panels.csv   one row per islet x site
  results/tables/S7A_panel_to_islet.csv        panel -> islet mapping

Run from anywhere:
    python Sfigure_7/code/figS6_WIS_complete_panels.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

FIG_ROOT = Path(__file__).resolve().parents[2]
SIMPLIFIED = FIG_ROOT.parent
S7 = FIG_ROOT / "Sfigure_7"
TABLES = S7 / "results" / "tables"
SOURCE_CSV = SIMPLIFIED / "manual_labels" / "derived" / "ablation_reanalysis_source.csv"
SCORING_NB = SIMPLIFIED / "manual_labels" / "source" / "Figure_3" / "manual_scoring_detail.nb"

sys.path.insert(0, str(FIG_ROOT / "code"))
from fig3_notebook import parse_notebook  # noqa: E402


def build_tables():
    """Return (panel rows, panel-to-islet mapping) for the 18-islet cohort."""
    src = pd.read_csv(SOURCE_CSV)
    if len(src) != 18:
        raise ValueError(f"expected the 18-islet cohort, found {len(src)} rows in {SOURCE_CSV}")
    parsed = parse_notebook(src, SCORING_NB)
    tgt = src.set_index("islet")

    rows, mapping = [], []
    for idx, islet in enumerate(src["islet"]):
        p = parsed[islet]
        pb, pa = p["before"], p["after"]
        sites = sorted(set(pb) | set(pa))
        ts = [int(x) for x in str(tgt.loc[islet, "target_set"]).split("+")]
        for s in sites:
            rows.append({
                "panel": idx + 1,
                "islet": islet,
                "site": s,
                "before_fraction": float(pb.get(s, 0.0)),
                "after_fraction": float(pa.get(s, 0.0)),
                "is_target": s in ts,
            })
        mapping.append({
            "panel": idx + 1,
            "islet": islet,
            "target_sites": "+".join(str(t) for t in ts),
            "n_before": int(tgt.loc[islet, "n_before"]),
            "n_after": int(tgt.loc[islet, "n_after"]),
            "observed_sites": ",".join(str(s) for s in sites),
            "newly_emerged_sites": ",".join(str(s) for s in sorted(set(pa) - set(pb))),
        })
    return pd.DataFrame(rows), pd.DataFrame(mapping)


def main() -> None:
    TABLES.mkdir(parents=True, exist_ok=True)
    panel_df, mapping = build_tables()
    panel_df.to_csv(TABLES / "S7A_WIS_complete_panels.csv", index=False, lineterminator="\n")
    mapping.to_csv(TABLES / "S7A_panel_to_islet.csv", index=False, lineterminator="\n")
    print(f"wrote Sfigure_7/results/tables/S7A_WIS_complete_panels.csv  "
          f"({len(panel_df)} rows, {mapping.islet.nunique()} islets)")
    print("wrote Sfigure_7/results/tables/S7A_panel_to_islet.csv")
    print("panel 1 =", mapping.islet.iloc[0], "| panel 18 =", mapping.islet.iloc[-1])


if __name__ == "__main__":
    main()
