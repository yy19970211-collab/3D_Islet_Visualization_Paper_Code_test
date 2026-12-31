r"""Figure 4D — Islet_1_3 wave-initiation-site frequency, 10G vs 10G+GCG.

Parses the shared Mathematica notebook ``manual_labels/source/Figure_4/Islet_1_3.nb``:
    m1islet310G    -> 10G condition        (grey)
    m1islet310Ggcg -> 10G + GCG condition  (green)

``"<r>"`` entries are round initiations without a local origin identity and are
excluded from the denominator (notebook comment: "r: round activation - dont count").
Ties (a wave assigned to several candidate sites) are split equally, matching the
Mathematica ``countf`` weighting used throughout the project.

Site key (from the notebook comment):
    1 = ndeltaFRCs, 2 = deltaFRCs, 3 = delta, 4/5/6 = ndeltanF
Delta-associated sites are 2 (deltaFRCs) and 3 (delta).

Input (read-only, shared source):
    Simplified_Code_SI/manual_labels/source/Figure_4/Islet_1_3.nb

Outputs (flat tables in Figure_4/results/tables/):
    fig4D_Islet_1_3_frequency.csv
    fig4D_Islet_1_3_summary.csv

Run:  python Figure_4/code/4D/analysis/plot_islet_1_3_frequency.py
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd

FIG4 = Path(__file__).resolve().parents[3]
PKG = FIG4.parent
NB = PKG / "manual_labels" / "source" / "Figure_4" / "Islet_1_3.nb"
OUT = FIG4 / "results" / "tables"
OUT.mkdir(parents=True, exist_ok=True)

COL_10G = "#808080"          # grey   (10G)
COL_GCG = "#1B993A"          # green  (10G + GCG)
LAB_10G, LAB_GCG = "10G", "10G + GCG"
SITE_KEY = {1: "nδFRCs", 2: "δFRCs", 3: "δ", 4: "nδnF", 5: "nδnF", 6: "nδnF"}
DELTA_SITES = {2, 3}


def load_nb_code(path):
    txt = Path(path).read_text(encoding="utf-8", errors="replace")
    out, i, n = [], 0, len(txt)
    while i < n:
        if txt[i] == '"':
            i += 1
            buf = []
            while i < n:
                if txt[i] == "\\" and i + 1 < n:
                    buf.append(txt[i:i + 2]); i += 2; continue
                if txt[i] == '"':
                    break
                buf.append(txt[i]); i += 1
            out.append("".join(buf)); i += 1
        else:
            i += 1
    return "".join(out)


def _parse_list(s, i):
    assert s[i] == "{"
    i += 1
    items = []
    while True:
        while i < len(s) and s[i] in " ,\n":
            i += 1
        if s[i] == "}":
            return items, i + 1
        if s[i] == "{":
            sub, i = _parse_list(s, i)
            items.append(sub)
        else:
            j = i
            while j < len(s) and s[j] not in " ,}":
                j += 1
            items.append(s[i:j]); i = j


def extract_assignments(code):
    assigns = {}
    for m in re.finditer(r"([A-Za-z][A-Za-z0-9]*)\s*=\s*\{", code):
        name = m.group(1)
        if name in assigns:
            continue
        try:
            lst, _ = _parse_list(code, code.index("{", m.start()))
        except Exception:
            continue
        assigns[name] = lst
    return assigns


def event_metrics(events):
    """Weighted site counts, classifiable/round/multi-origin event counts."""
    counts: dict[int, float] = {}
    n_round = 0
    n_multi = 0
    for item in events:
        if isinstance(item, list):
            sites = [int(x) for x in item]
            if len(sites) > 1:
                n_multi += 1
            for x in sites:
                counts[x] = counts.get(x, 0.0) + 1.0 / len(sites)
        elif "<r" in str(item):
            n_round += 1
        else:
            s = int(item)
            counts[s] = counts.get(s, 0.0) + 1.0
    n = len(events) - n_round
    frac = {k: v / n for k, v in counts.items()}
    return frac, n, n_round, n_multi


def main():
    code = load_nb_code(NB)
    assigns = extract_assignments(code)
    before = assigns["m1islet310G"]
    after = assigns["m1islet310Ggcg"]

    p10g, n10g, r10g, m10g = event_metrics(before)
    pgcg, ngcg, rgcg, mgcg = event_metrics(after)
    sites = sorted(set(p10g) | set(pgcg))
    print("10G     n=%d (+%d round)  %s" % (n10g, r10g, {k: round(p10g.get(k, 0.0), 4) for k in sites}))
    print("10G+GCG n=%d (+%d round)  %s" % (ngcg, rgcg, {k: round(pgcg.get(k, 0.0), 4) for k in sites}))

    df = pd.DataFrame({
        "site": sites,
        "site_key": [SITE_KEY.get(s, "") for s in sites],
        "is_delta_associated": [int(s in DELTA_SITES) for s in sites],
        "fraction_10G": [p10g.get(s, 0.0) for s in sites],
        "fraction_10G_GCG": [pgcg.get(s, 0.0) for s in sites],
        "change_pp": [100 * (pgcg.get(s, 0.0) - p10g.get(s, 0.0)) for s in sites],
        "count_10G": [p10g.get(s, 0.0) * n10g for s in sites],
        "count_10G_GCG": [pgcg.get(s, 0.0) * ngcg for s in sites],
    })
    df.to_csv(OUT / "fig4D_Islet_1_3_frequency.csv", index=False, lineterminator="\n")

    d10 = sum(p10g.get(s, 0.0) for s in sites if s in DELTA_SITES)
    dgcg = sum(pgcg.get(s, 0.0) for s in sites if s in DELTA_SITES)
    summary = pd.DataFrame([
        dict(condition="10G", n_events_total=len(before), n_classifiable=n10g, n_round=r10g,
             n_multi_origin=m10g, multi_origin_fraction=m10g / n10g,
             n_sites_with_origin=len(p10g), delta_associated_share=d10,
             delta_associated_change_pp=np.nan),
        dict(condition="10G+GCG", n_events_total=len(after), n_classifiable=ngcg, n_round=rgcg,
             n_multi_origin=mgcg, multi_origin_fraction=mgcg / ngcg,
             n_sites_with_origin=len(pgcg), delta_associated_share=dgcg,
             delta_associated_change_pp=100 * (dgcg - d10)),
    ])
    summary.to_csv(OUT / "fig4D_Islet_1_3_summary.csv", index=False, lineterminator="\n")
    print("delta-associated share: %.1f%% -> %.1f%% (%+.1f pp)" % (100 * d10, 100 * dgcg, 100 * (dgcg - d10)))
    print("classifiable: 10G=%d, 10G+GCG=%d | round excluded: %d, %d" % (n10g, ngcg, r10g, rgcg))
    print("Wrote fig4D_Islet_1_3_frequency.csv and fig4D_Islet_1_3_summary.csv to results/tables/.")


if __name__ == "__main__":
    main()
