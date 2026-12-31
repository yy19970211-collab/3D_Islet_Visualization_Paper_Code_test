"""Rebuild the islet-level ablation source table from the shared manual labels.

Inputs (read-only, under ``Simplified_Code_SI/manual_labels/``):
  - ``source/Figure_3/manual_scoring_detail.nb``     manual wave-by-wave site assignments
  - ``source/Figure_3/laser_ablation_original.xlsx``  summary table (2nd-site fractions, notes)

Canonical derived table:
  - ``derived/ablation_reanalysis_source.csv``

All wave fractions (n_before/n_after, target, strongest non-target competitor,
post-ablation dominant site, entropy) are recomputed directly from the notebook.
The ablated target site number(s) are an experimental-design annotation
(``TARGET`` below, from the ablation notebook / pptx) and are not present in the
two summary files.

By default the script rebuilds the table in memory and verifies that it matches
the canonical derived CSV (byte-identical when possible, otherwise numerically).
``--out PATH`` writes the rebuilt table to an explicit path instead (the shared
``manual_labels/derived`` copy is never modified by this package).

Run from anywhere:
    python code/build_source_from_nb.py            # verify against canonical derived CSV
    python code/build_source_from_nb.py --out work/ablation_reanalysis_source.csv
"""
from __future__ import annotations

import argparse
import math
import re
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd

FIG_ROOT = Path(__file__).resolve().parents[1]
SIMPLIFIED = FIG_ROOT.parent
MANUAL_SOURCE = SIMPLIFIED / "manual_labels" / "source" / "Figure_3"
MANUAL_DERIVED = SIMPLIFIED / "manual_labels" / "derived"
NB = MANUAL_SOURCE / "manual_scoring_detail.nb"
XLSX = MANUAL_SOURCE / "laser_ablation_original.xlsx"
CANONICAL = MANUAL_DERIVED / "ablation_reanalysis_source.csv"

# Ablated target site number(s) per islet (design annotation from the experiment).
TARGET = {
    "Islet_1_1": "1", "Islet_2_6": "1", "Islet_3_1": "1", "Islet_3_2": "2",
    "Islet_3_3": "2", "Islet_4_1": "1", "Islet_4_2": "3", "Islet_5_1": "2",
    "Islet_5_2": "1", "Islet_6_1": "1", "Islet_6_2": "4", "Islet_7_2": "1",
    "Islet_10_1": "1", "Islet_10_2": "1", "Islet_10_4": "4", "Islet_11_1": "4",
    "Islet_12_1": "1+4", "Islet_12_2": "1",
}


def linearize(text: str) -> str:
    text = text.replace("\\\r\n", "").replace("\\\n", "")
    return "".join(re.findall(r'"((?:[^"\\]|\\.)*)"', text, re.DOTALL))


def get_list(linear: str, name: str):
    i = linear.index(name)
    j = linear.index("=", i)
    k = linear.index(";", j)
    cleaned = "".join(ch for ch in linear[j + 1:k] if ch in "0123456789,{}")
    return eval(cleaned.replace("{", "[").replace("}", "]"))


def countf(events):
    counts: dict[int, float] = {}
    for e in events:
        if isinstance(e, list):
            for x in e:
                counts[x] = counts.get(x, 0.0) + 1.0 / len(e)
        else:
            counts[e] = counts.get(e, 0.0) + 1.0
    n = len(events)
    return {k: v / n for k, v in counts.items()}, n


def entropy(p: dict[int, float]) -> float:
    return float(-sum(v * math.log(v) for v in p.values() if v > 0))


def build_df() -> pd.DataFrame:
    linear = linearize(NB.read_text(encoding="utf-8", errors="replace"))

    ws = openpyxl.load_workbook(XLSX, data_only=True)["Sheet1"]
    xr = {r[0]: r for r in ws.iter_rows(min_row=2, values_only=True) if r[0]}

    rows = []
    for islet in TARGET:
        base = "islet" + islet.replace("Islet_", "").replace("_", "")
        pb, n_before = countf(get_list(linear, base + "10G"))
        pa, n_after = countf(get_list(linear, base + "abla"))
        ts = [int(x) for x in TARGET[islet].split("+")]
        target_before = sum(pb.get(t, 0.0) for t in ts)
        target_after = sum(pa.get(t, 0.0) for t in ts)

        nontarget = sorted(s for s in pb if s not in ts)
        if nontarget:
            mx = max(pb[s] for s in nontarget)
            tied = sorted(s for s in nontarget if abs(pb[s] - mx) < 1e-12)
            n_ties = len(tied)
            secondary_before = float(np.mean([pb[s] for s in tied]))
            secondary_after = float(pa.get(tied[0], 0.0)) if n_ties == 1 else np.nan
            secondary_after_tiemean = float(np.mean([pa.get(s, 0.0) for s in tied]))
            strongest = "+".join(str(s) for s in tied)
        else:
            n_ties = 0
            secondary_before = secondary_after = secondary_after_tiemean = np.nan
            strongest = np.nan

        postdom_site = max(pa, key=lambda s: (pa[s], -s))
        x = xr[islet]
        rows.append(dict(
            islet=islet, n_before=n_before, n_after=n_after, target_set=TARGET[islet],
            target_match_error=abs(target_before - x[1]),
            target_before=target_before, target_after=target_after,
            target_delta=target_after - target_before,
            strongest_nontarget_sites=strongest, n_strongest_ties=n_ties,
            secondary_before=secondary_before, secondary_after=secondary_after,
            secondary_after_tiemean=secondary_after_tiemean,
            postdom_site=postdom_site,
            postdom_before=pb.get(postdom_site, 0.0), postdom_after=pa[postdom_site],
            postdom_preexisting=postdom_site in pb, postdom_is_target=postdom_site in ts,
            entropy_before=entropy(pb), entropy_after=entropy(pa),
            xlsx_2nd_before=x[7], xlsx_2nd_after=x[8],
            note=x[11] if x[11] else "",
        ))

    return pd.DataFrame(rows)


def check(df: pd.DataFrame) -> bool:
    if not CANONICAL.is_file():
        print(f"ERROR: canonical derived table not found: {CANONICAL}")
        return False
    rebuilt = df.to_csv(index=False, lineterminator="\n")
    canonical = CANONICAL.read_text(encoding="utf-8")
    if rebuilt == canonical:
        print(f"OK: rebuilt source table is byte-identical to {CANONICAL} "
              f"({len(df)} islets)")
        return True
    on_disk = pd.read_csv(CANONICAL)
    try:
        pd.testing.assert_frame_equal(df, on_disk, check_dtype=False,
                                      check_exact=False, rtol=1e-12, atol=1e-12)
    except AssertionError as exc:
        print(f"ERROR: rebuilt source table differs from {CANONICAL}: {exc}")
        return False
    print(f"OK: rebuilt source table matches {CANONICAL} numerically "
          f"({len(df)} islets; serialisation differs)")
    return True


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0] if __doc__ else None)
    ap.add_argument("--out", type=Path, default=None,
                    help="write the rebuilt CSV to this path instead of checking the canonical table")
    args = ap.parse_args()

    df = build_df()
    if args.out is not None:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(args.out, index=False, lineterminator="\n")
        print(f"wrote {args.out}  ({len(df)} islets)")
        return 0

    ok = check(df)
    print(df[["islet", "n_before", "n_after", "target_before", "target_after"]].to_string(index=False))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
