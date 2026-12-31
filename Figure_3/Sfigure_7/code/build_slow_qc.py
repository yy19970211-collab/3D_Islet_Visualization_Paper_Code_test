"""Rebuild the S7 slow-oscillation QC table without rewriting any rlt/all_ori.

The canonical S7 machine records in ``Figure_3/Sfigure_7/data/machine/data/``
already have the manually flagged slow oscillations emptied.  This generator
reconstructs the audit trail ``work/fig3_removed_slow_oscillations.csv``
from the minimal raw ablation inputs bundled under ``Figure_3/data/raw_data/ablation/``:

  data/raw_data/ablation/DTG_ablation_Interagted/<Islet>/segfeature/slowse10G1.mat
  data/raw_data/ablation/DTG_ablation_Interagted/<Islet>/segfeature/slowse10Gabla.mat
      Manual 1-based row indices of slow oscillations (authoritative list).
  data/raw_data/ablation/DTG_wave_origin_calculation/<Islet>/10G_1_round_rlt.mat
  data/raw_data/ablation/DTG_wave_origin_calculation/<Islet>/10G_abla_rlt.mat
      Pre-QC exported wave origins.  Needed for ``origin_cells`` (the number of
      cells in the slow record's origin); read-only here.

The canonical cleared records are used only as a read-only cross-check:

  Figure_3/Sfigure_7/data/machine/data/<Islet>/10G_{1_round,abla}_rlt.mat
  Figure_3/Sfigure_7/data/machine/data/<Islet>/10G_{1_round,abla}_all_ori.mat

Output (109 rows: 47 pre / 62 post, 14 islets; CRLF as in the shipped file):

  Figure_3/Sfigure_7/work/fig3_removed_slow_oscillations.csv

Checks performed before anything is written:
  * every manual slow index is in range and is exactly the set of records
    exported with a non-empty origin cluster and an empty mean path;
  * in the canonical cleaned rlt, those rows are empty and every other origin
    cluster / mean path still matches the pre-QC export;
  * the canonical all_ori table is reproduced from the cleaned rlt.

This script deliberately has no mode that rewrites rlt or all_ori files.

Run from anywhere:
    python Figure_3/Sfigure_7/code/build_slow_qc.py            # write QC table
    python Figure_3/Sfigure_7/code/build_slow_qc.py --check    # verify only
    python Figure_3/Sfigure_7/code/build_slow_qc.py --out TMP  # alternate output
"""
from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.io import loadmat

COHORT = [
    "Islet_1_1", "Islet_2_6", "Islet_3_1", "Islet_3_2", "Islet_3_3",
    "Islet_4_1", "Islet_4_2", "Islet_5_1", "Islet_5_2", "Islet_6_1",
    "Islet_6_2", "Islet_7_2", "Islet_10_1", "Islet_10_2", "Islet_10_4",
    "Islet_11_1", "Islet_12_1", "Islet_12_2",
]
PHASES = [
    dict(tag="10G", rlt="10G_1_round_rlt.mat", ori="10G_1_round_all_ori.mat",
         slow="slowse10G1.mat"),
    dict(tag="abla", rlt="10G_abla_rlt.mat", ori="10G_abla_all_ori.mat",
         slow="slowse10Gabla.mat"),
]
EXPECTED_ROWS = 109
EXPECTED_BY_PHASE = {"10G": 47, "abla": 62}
EXPECTED_ISLETS_AFFECTED = 14
LINETERMINATOR = "\r\n"  # match the shipped/manifest table byte-for-byte


FIG_ROOT = Path(__file__).resolve().parents[2]
S7 = FIG_ROOT / "Sfigure_7"
DATA = S7 / "data" / "machine" / "data"
RESULTS = S7 / "work"
RAW_INTEGRATED = FIG_ROOT / "data" / "raw_data" / "ablation" / "DTG_ablation_Interagted"
RAW_ORIGIN = FIG_ROOT / "data" / "raw_data" / "ablation" / "DTG_wave_origin_calculation"
OUT = RESULTS / "fig3_removed_slow_oscillations.csv"
FINAL = S7 / "results" / "tables" / "S7_QC_removed_slow_oscillations.csv"


def load_var(path: Path):
    return loadmat(str(path))["Expression1"]


def origin_clusters(record):
    """Return each origin cluster of one rlt record as a 1-D integer array."""
    ori = np.asarray(record)
    if ori.size == 0:
        return []
    if ori.dtype.kind == "O":
        return [np.ravel(z).astype(np.int64) for z in ori.ravel() if np.ravel(z).size]
    return [np.ravel(ori).astype(np.int64)]


def origin_signature(record):
    """Semantic origin content, ignoring 1-D vs row-vector storage shape."""
    return tuple(tuple(c.tolist()) for c in origin_clusters(record))


def is_slow_record(rlt, i: int) -> bool:
    """Slow oscillations exported as one whole-cluster origin with no path."""
    return np.asarray(rlt[i, 0]).size > 0 and np.asarray(rlt[i, 1]).size == 0


def paths_close(a, b) -> bool:
    a = np.asarray(a, dtype=float).ravel()
    b = np.asarray(b, dtype=float).ravel()
    if a.shape != b.shape:
        return False
    if a.size == 0:
        return True
    return bool(np.allclose(a, b, rtol=1e-12, atol=1e-12, equal_nan=True))


def origin_pairs(rlt) -> set[tuple[int, int]]:
    """Origin-frequency table {(occurrences, cell)}: pure function of the rlt."""
    counts: Counter[int] = Counter()
    for i in range(rlt.shape[0]):
        for cluster in origin_clusters(rlt[i, 0]):
            counts.update(int(c) for c in cluster)
    return {(int(n), int(cell)) for cell, n in counts.items()}


def build_table() -> pd.DataFrame:
    # Lexicographic islet order (10_1 ... 12_2, 1_1, ...) reproduces the shipped
    # row order, which is also the order used by the original rebuild script.
    islets = sorted(d.name for d in DATA.iterdir()
                    if d.is_dir() and d.name.startswith("Islet_"))
    if set(islets) != set(COHORT) or len(islets) != len(COHORT):
        raise RuntimeError(f"S7 machine data islets differ from the 18-islet cohort: {islets}")

    removed: list[dict] = []
    for islet in islets:
        for phase in PHASES:
            slow_file = RAW_INTEGRATED / islet / "segfeature" / phase["slow"]
            raw_file = RAW_ORIGIN / islet / phase["rlt"]
            clean_file = DATA / islet / phase["rlt"]
            ori_file = DATA / islet / phase["ori"]
            for f in (slow_file, raw_file, clean_file, ori_file):
                if not f.is_file():
                    raise FileNotFoundError(f"required input missing: {f}")

            slow = sorted({int(x) for x in np.ravel(load_var(slow_file)).tolist()})
            raw = load_var(raw_file)
            clean = load_var(clean_file)
            if raw.shape != clean.shape:
                raise RuntimeError(f"{islet} {phase['tag']}: raw/clean rlt shape mismatch "
                                   f"{raw.shape} vs {clean.shape}")
            n_osc = raw.shape[0]
            if any(i < 1 or i > n_osc for i in slow):
                raise RuntimeError(f"{islet} {phase['tag']}: slow index out of range 1..{n_osc}: {slow}")
            detected = {i + 1 for i in range(n_osc) if is_slow_record(raw, i)}
            if detected != set(slow):
                raise RuntimeError(f"{islet} {phase['tag']}: manual slow list {slow} != "
                                   f"records flagged slow by exported shape {sorted(detected)}")

            # Cross-check the canonical cleaned rlt against the pre-QC export.
            slow_set = set(slow)
            for i in range(n_osc):
                c_ori = np.asarray(clean[i, 0])
                c_path = np.asarray(clean[i, 1])
                if i + 1 in slow_set:
                    if c_ori.size or c_path.size:
                        raise RuntimeError(f"{islet} {phase['tag']} osc {i + 1}: canonical "
                                           "cleaned rlt is not empty at a slow index")
                elif origin_signature(raw[i, 0]) != origin_signature(clean[i, 0]):
                    raise RuntimeError(f"{islet} {phase['tag']} osc {i + 1}: canonical "
                                       "cleaned origin differs from pre-QC export")
                elif not paths_close(raw[i, 1], clean[i, 1]):
                    raise RuntimeError(f"{islet} {phase['tag']} osc {i + 1}: canonical "
                                       "cleaned mean path differs from pre-QC export")

            can_ori = {(int(a), int(b)) for a, b in load_var(ori_file)}
            if origin_pairs(clean) != can_ori:
                raise RuntimeError(f"{islet} {phase['tag']}: origin frequencies computed "
                                   "from the cleaned rlt do not reproduce the canonical all_ori")

            for i in slow:
                removed.append({
                    "islet": islet,
                    "phase": phase["tag"],
                    "osc": int(i),
                    "origin_cells": int(np.asarray(raw[i - 1, 0]).size),
                })

    df = pd.DataFrame(removed, columns=["islet", "phase", "osc", "origin_cells"])
    counts = {k: int(v) for k, v in df.phase.value_counts().items()}
    if len(df) != EXPECTED_ROWS or counts != EXPECTED_BY_PHASE \
            or df.islet.nunique() != EXPECTED_ISLETS_AFFECTED:
        raise RuntimeError(
            f"slow-oscillation QC counts changed: {len(df)} rows, {counts}, "
            f"{df.islet.nunique()} islets; expected {EXPECTED_ROWS}, "
            f"{EXPECTED_BY_PHASE}, {EXPECTED_ISLETS_AFFECTED}")
    return df


def csv_bytes(df: pd.DataFrame) -> bytes:
    return df.to_csv(index=False, lineterminator=LINETERMINATOR).encode("utf-8")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true",
                    help="validate inputs and compare with the existing QC table; write nothing")
    ap.add_argument("--out", type=Path, default=None,
                    help="alternative output path for write or --check (default: package table)")
    args = ap.parse_args()
    target = args.out if args.out is not None else OUT

    df = build_table()
    payload = csv_bytes(df)
    counts = {k: int(v) for k, v in df.phase.value_counts().items()}
    summary = (f"{len(df)} rows: 10G {counts['10G']}, abla {counts['abla']}; "
               f"{df.islet.nunique()} islets affected")

    if args.check:
        # The work/ copy is removed after a successful run_all; fall back to the
        # shipped S7 QC table (same content, LF line endings, ``osc`` renamed).
        if target == OUT and not target.is_file() and FINAL.is_file():
            target = FINAL
            payload = (df.rename(columns={"osc": "oscillation_index"})
                         .to_csv(index=False, lineterminator="\n").encode("utf-8"))
        if not target.is_file():
            raise SystemExit(f"CHECK FAILED: {target} does not exist")
        existing = target.read_bytes()
        if existing != payload:
            raise SystemExit(f"CHECK FAILED: {target} differs from the regenerated table "
                             f"({len(existing)} vs {len(payload)} bytes, "
                             f"{len(existing.splitlines())} vs {len(payload.splitlines())} lines)")
        print(f"OK: {target} matches the regenerated table ({summary})")
        return 0

    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_bytes(payload)
    print(f"wrote {target} ({summary})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
