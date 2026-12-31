"""Figure 4D — manual wave-origin labels for the representative islet Islet_1_3.

The shared manual-label workbook
``Simplified_Code_SI/manual_labels/source/Figure_4/Figure_4_GCG_mannually_labelled.xlsx``
(sheets 10G / 10G_GCG) holds the per-wave manual origin labels of the
representative islet shown in Figure 4D (Islet_1_3 / M1-I3):
10G = 55 classifiable + 3 round events; 10G+GCG = 60 classifiable + 1 round event.
The same lists are embedded in ``manual_labels/source/Figure_4/Islet_1_3.nb`` and
parsed by ``code/4D/analysis/plot_islet_1_3_frequency.py``.

This script parses the workbook, cross-checks the tidy label table against the
shared derived table ``manual_labels/derived/fig4D_manual_origin_labels.csv``, and
cross-checks the 1/k weighted counts against the Figure 4D frequency table.  The
tidy label table itself is NOT copied here: it lives only in
``manual_labels/derived/fig4D_manual_origin_labels.csv`` (read-only).

Inputs (read-only, shared):
    manual_labels/source/Figure_4/Figure_4_GCG_mannually_labelled.xlsx
    manual_labels/derived/fig4D_manual_origin_labels.csv
    results/tables/fig4D_Islet_1_3_frequency.csv
        (produced by code/4D/analysis/plot_islet_1_3_frequency.py)

Output (flat table in Figure_4/results/tables/):
    fig4D_manual_origin_summary.csv

Run:  python Figure_4/code/4D/fig4D_manual_labels.py
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

FIG4 = Path(__file__).resolve().parents[2]
PKG = FIG4.parent
XLSX = PKG / "manual_labels" / "source" / "Figure_4" / "Figure_4_GCG_mannually_labelled.xlsx"
LABELS_CANON = PKG / "manual_labels" / "derived" / "fig4D_manual_origin_labels.csv"
REF = FIG4 / "results" / "tables" / "fig4D_Islet_1_3_frequency.csv"
OUT = FIG4 / "results" / "tables"
OUT.mkdir(parents=True, exist_ok=True)

SHEETS = [("10G", "10G"), ("10G_GCG", "10G+GCG")]
DELTA_SITES = {2, 3}


def parse_label(raw: str):
    s = str(raw).strip()
    if s.lower() in ("r", "<r>", "<r"):
        return [], True
    sites = [int(x) for x in s.split(",") if x.strip() != ""]
    return sites, False


def main():
    xls = pd.ExcelFile(XLSX)
    rows = []
    summary = []
    for sheet, cond in SHEETS:
        df = pd.read_excel(xls, sheet_name=sheet)
        time_col = df.columns[0]
        label_col = df.columns[1]
        counts: dict[int, float] = {}
        n_multi = 0
        n_round = 0
        for idx, r in enumerate(df.to_dict("records"), start=1):
            raw = r[label_col]
            sites, is_round = parse_label(raw)
            if is_round:
                n_round += 1
            else:
                if len(sites) > 1:
                    n_multi += 1
                for s in sites:
                    counts[s] = counts.get(s, 0.0) + 1.0 / len(sites)
            rows.append(dict(condition=cond, event_index=idx,
                             event_time_s=float(r[time_col]),
                             label_raw=str(raw), origins=";".join(map(str, sites)),
                             n_origins=len(sites), is_round=int(is_round)))
        n_class = len(df) - n_round
        delta_share = sum(v for k, v in counts.items() if k in DELTA_SITES) / n_class
        summary.append(dict(
            condition=cond, n_events_total=len(df), n_classifiable=n_class,
            n_round=n_round, n_multi_origin=n_multi,
            multi_origin_fraction=n_multi / n_class,
            n_sites_with_origin=len(counts), delta_associated_share=delta_share,
            site_1_count=counts.get(1, 0.0), site_2_count=counts.get(2, 0.0),
            site_3_count=counts.get(3, 0.0), site_4_count=counts.get(4, 0.0),
            site_5_count=counts.get(5, 0.0), site_6_count=counts.get(6, 0.0),
        ))
    labels = pd.DataFrame(rows)

    # --- cross-check parsed labels against the shared canonical derived table ---
    if LABELS_CANON.exists():
        can = pd.read_csv(LABELS_CANON)
        key = ["condition", "event_index"]
        chk = labels.merge(can, on=key, how="outer", suffixes=("_new", "_can"),
                           indicator=True)
        both = chk[chk._merge == "both"]
        same_text = bool((both["label_raw_new"].astype(str) == both["label_raw_can"].astype(str)).all()
                         and (both["origins_new"].fillna("") == both["origins_can"].fillna("")).all())
        same_int = bool((both["n_origins_new"].astype(int) == both["n_origins_can"].astype(int)).all()
                        and (both["is_round_new"].astype(int) == both["is_round_can"].astype(int)).all())
        print(f"cross-check manual origin labels vs shared derived: rows new={len(labels)} "
              f"canonical={len(can)} matched={len(both)} text_equal={same_text} int_equal={same_int}")
        if len(chk) != len(labels) or not same_text or not same_int:
            raise SystemExit("ERROR: parsed 4D labels do not match manual_labels/derived/fig4D_manual_origin_labels.csv")

    summ = pd.DataFrame(summary)
    summ.to_csv(OUT / "fig4D_manual_origin_summary.csv", index=False, lineterminator="\n")

    # cross-check 1/k weighted counts against the canonical 4D frequency table
    ref = pd.read_csv(REF)
    for r in summ.itertuples():
        col = "count_10G" if r.condition == "10G" else "count_10G_GCG"
        got = np.array([getattr(r, f"site_{k}_count") for k in range(1, 7)], float)
        want = ref.set_index("site")[col].reindex(range(1, 7)).fillna(0).to_numpy(float)
        diff = float(np.abs(got - want).max())
        print(f"{r.condition:8s}: n={r.n_classifiable} (+{r.n_round} round), "
              f"multi-origin {r.n_multi_origin} ({100*r.multi_origin_fraction:.1f}%), "
              f"delta-associated share {100*r.delta_associated_share:.1f}%, "
              f"max |count - canonical| = {diff:.3g}")
        if diff > 1e-9:
            raise SystemExit("ERROR: 4D manual labels do not reproduce the 4D frequency table")

    print("Wrote fig4D_manual_origin_summary.csv. Tidy labels remain only at "
          "manual_labels/derived/fig4D_manual_origin_labels.csv.")


if __name__ == "__main__":
    main()
