#!/usr/bin/env python3
"""Build the Figure 2D / S4D fast-only K-score input manifest from package data.

Output:
    Figure_2/results/tables/fig2_radial_fast_input_manifest.csv
        22 rows x 7 columns, CRLF line endings:
        drug, islet, n_rows, n_slow_removed, n_nonempty, equal_to_fast_non_slow,
        slow_indices_1based

Inputs read (package-relative)
------------------------------
Simplified_Code_SI/raw_to_WI/islet_manifest.csv
    Selects the 22 IF islets (``if22 == 1``) and their ``raw_dir``.
Figure_2/data/<raw_dir>/save result/10G_1_round_rlt.mat
    Fast-wave records before slow-wave removal.
Figure_2/data/<raw_dir>/save result/slow_seg.mat
    Slow-wave flags; the first row holds the 1-based 10G row indices.
Figure_2/data/Figure_2D/data/<cohort>/<islet>/wave_origins_rlt.mat
    Canonical fast-only K-score inputs (slow rows removed, row order and
    empty-origin "no wave" rows preserved).

Column definitions
------------------
n_rows                  Fast-only records in canonical wave_origins_rlt.mat.
                        Equals raw rows minus n_slow_removed.
n_slow_removed          Number of unique 1-based rows flagged slow in slow_seg.mat.
n_nonempty              Fast-only records with a non-empty wave-origin cell union.
equal_to_fast_non_slow  Number of fast-only rows that correspond 1:1, in retained
                        row order and wave-presence status (empty vs non-empty
                        origin), to the raw rows left after slow removal.
slow_indices_1based     Sorted slow row indices rendered as a Python list literal
                        (e.g. ``[]``, ``[16]``, ``[1, 6, 13, 20]``).

Notes on the minimal raw_data copy
----------------------------------
Only the files this step reads are shipped: for the 22 IF islets,
``save result/10G_1_round_rlt.mat`` and (when present) ``save result/slow_seg.mat``
under the islet's ``raw_dir``; 42 files in total.  For the 22 IF islets the raw
row counts, slow flags, retained row order and empty / non-empty wave positions
agree 1:1 with the canonical fast-only inputs (1046 raw rows - 75 slow rows =
971 fast-only rows; 963 non-empty events).  The shipped
``equal_to_fast_non_slow`` column equals n_rows for all 22 islets.

Twenty of the 22 islets ship ``slow_seg.mat`` in raw_data.  GCG Islet_1_3 and
GCG Islet_4_1 have no ``slow_seg.mat``; all of their raw rows are retained in
the canonical inputs (47/47 and 65/65).  A missing file is therefore treated as
zero slow flags only when raw and canonical row counts agree;
``--strict-slow-files`` turns that case into an error.

Usage (from the package root)
-----------------------------
    python Figure_2/code/2D/build_fig2_fast_input_manifest.py
    python Figure_2/code/2D/build_fig2_fast_input_manifest.py --check
"""
from __future__ import annotations

import argparse
import csv
import io
import re
import sys
from pathlib import Path

import numpy as np
import scipy.io as sio

HERE = Path(__file__).resolve()
FIG2 = HERE.parents[2]  # .../Figure_2
ROOT = FIG2.parent      # .../Simplified_Code_SI
OUT = FIG2 / "results" / "tables" / "fig2_radial_fast_input_manifest.csv"
COHORT_ORDER = {"CYN": 0, "GCG": 1}  # shipped manifest order: 10 CYN, then 12 GCG
COLUMNS = [
    "drug",
    "islet",
    "n_rows",
    "n_slow_removed",
    "n_nonempty",
    "equal_to_fast_non_slow",
    "slow_indices_1based",
]
ISLET_RE = re.compile(r"^Islet_(\d+)_(\d+)$")


def load_expression(path: Path):
    """Load the expression variable from a Figure 2 MAT export."""
    mat = sio.loadmat(str(path))
    keys = [k for k in mat if not k.startswith("__")]
    if not keys:
        return None
    for key in ("Expression1", "wave_origins_rlt", "wave_origins"):
        if key in mat:
            return mat[key]
    return mat[keys[0]]


def iter_records(rlt):
    """Yield one list of fields per wave record from a MAT cell array."""
    arr = np.asarray(rlt)
    if arr.dtype != object:
        raise ValueError(f"expected object cell array, got {arr.dtype} {arr.shape}")
    if arr.ndim == 1:
        for element in arr:
            e = np.asarray(element)
            if e.dtype == object and e.ndim >= 1:
                yield list(e.ravel())
            else:
                yield [element]
    elif arr.ndim == 2:
        for i in range(arr.shape[0]):
            row = np.asarray(arr[i])
            if row.ndim == 0:
                yield [arr[i]]
            else:
                yield list(row.ravel())
    else:
        raise ValueError(f"unsupported record array shape {arr.shape}")


def _collect_ints(value, out: list) -> None:
    a = np.asarray(value)
    if a.size == 0:
        return
    if a.dtype == object:
        for item in a.ravel():
            _collect_ints(item, out)
    elif a.dtype.kind in "iu":
        out.append(np.ravel(a).astype(np.int64))


def origin_union(fields) -> list[int]:
    """Sorted union of 1-based wave-origin cell indices in one record."""
    out: list = []
    for f in fields:
        _collect_ints(f, out)
    return sorted({int(v) for c in out if c.size for v in np.ravel(c)})


def _int_values(x) -> list[int]:
    a = np.asarray(x)
    if a.size == 0:
        return []
    if a.dtype == object:
        out: list[int] = []
        for item in a.ravel():
            out.extend(_int_values(item))
        return out
    return [int(v) for v in np.ravel(a)]


def parse_slow_indices(path: Path) -> list[int] | None:
    """Return sorted unique 1-based 10G slow indices, or None if file is absent.

    Handles the numeric / object 2-row exports, object 1-D exports and empty
    (variable-free) MAT files encountered in the raw data archive.
    """
    if not path.is_file():
        return None
    var = load_expression(path)
    if var is None:  # empty MAT file -> no slow rows
        return []
    a = np.asarray(var)
    if a.size == 0:
        return []
    if a.dtype == object:
        if a.ndim == 2 and a.shape[0] == 2:
            vals = _int_values(a[0, :])
        elif a.ndim == 1 and a.shape[0] >= 2:
            vals = _int_values(a[0])
        else:
            vals = _int_values(a)
        return sorted(set(vals))
    if a.ndim == 2 and a.shape[0] == 2:
        return sorted(set(_int_values(a[0])))
    if a.ndim == 1 and a.shape[0] == 2:
        return [int(a[0])]
    return sorted(set(_int_values(a)))


def islet_sort_key(row: dict) -> tuple[int, int, int]:
    m = ISLET_RE.match(row["islet"])
    if not m:
        raise ValueError(f"unexpected islet name in raw_to_WI/islet_manifest.csv: {row['islet']!r}")
    return (COHORT_ORDER.get(row["cohort"], 99), int(m.group(1)), int(m.group(2)))


def load_if22_manifest(root: Path) -> list[dict]:
    manifest_path = root / "raw_to_WI" / "islet_manifest.csv"
    with manifest_path.open(encoding="utf-8-sig", newline="") as fh:
        rows = [r for r in csv.DictReader(fh) if r["if22"] == "1"]
    rows.sort(key=islet_sort_key)
    return rows


def build_rows(root: Path, strict_slow_files: bool = False) -> tuple[list[dict], dict]:
    """Compute the 22 manifest rows and return (rows, diagnostics)."""
    rows: list[dict] = []
    diag = {
        "islets": 0,
        "raw_rows": 0,
        "slow_removed": 0,
        "rows": 0,
        "nonempty": 0,
        "equal": 0,
        "origin_equal": 0,
        "missing_slow": [],
    }
    for meta in load_if22_manifest(root):
        cohort, islet = meta["cohort"], meta["islet"]
        fig2 = root / "Figure_2"
        raw_dir = fig2 / "data" / meta["raw_dir"] / "save result"
        raw_path = raw_dir / "10G_1_round_rlt.mat"
        slow_path = raw_dir / "slow_seg.mat"
        canon_path = fig2 / "data" / "Figure_2D" / "data" / cohort / islet / "wave_origins_rlt.mat"
        if not raw_path.is_file():
            raise FileNotFoundError(f"{cohort}/{islet}: raw fast input missing: {raw_path}")
        if not canon_path.is_file():
            raise FileNotFoundError(f"{cohort}/{islet}: canonical fast-only input missing: {canon_path}")

        raw_records = [origin_union(f) for f in iter_records(load_expression(raw_path))]
        canon_records = [origin_union(f) for f in iter_records(load_expression(canon_path))]
        slow = parse_slow_indices(slow_path)
        if slow is None:
            if strict_slow_files:
                raise FileNotFoundError(f"{cohort}/{islet}: slow_seg.mat missing (--strict-slow-files): {slow_path}")
            slow = []
            diag["missing_slow"].append(f"{cohort}/{islet}")
            if len(raw_records) != len(canon_records):
                raise RuntimeError(
                    f"{cohort}/{islet}: slow_seg.mat is missing and raw rows ({len(raw_records)}) "
                    f"!= canonical rows ({len(canon_records)}); cannot infer slow flags"
                )

        slow_set = set(slow)
        bad = sorted(i for i in slow_set if not 1 <= i <= len(raw_records))
        if bad:
            raise RuntimeError(f"{cohort}/{islet}: slow indices out of range 1..{len(raw_records)}: {bad}")
        kept_raw = [u for idx, u in enumerate(raw_records, start=1) if idx not in slow_set]

        if len(canon_records) != len(kept_raw):
            raise RuntimeError(
                f"{cohort}/{islet}: canonical fast-only rows ({len(canon_records)}) != "
                f"raw rows minus slow rows ({len(raw_records)} - {len(slow_set)} = {len(kept_raw)})"
            )
        n_nonempty = sum(1 for u in canon_records if u)
        raw_nonempty = sum(1 for u in kept_raw if u)
        if raw_nonempty != n_nonempty:
            raise RuntimeError(
                f"{cohort}/{islet}: non-empty events differ between raw non-slow rows "
                f"({raw_nonempty}) and canonical fast-only rows ({n_nonempty})"
            )
        equal_rows = sum(1 for raw_u, can_u in zip(kept_raw, canon_records) if bool(raw_u) == bool(can_u))
        origin_equal = sum(1 for raw_u, can_u in zip(kept_raw, canon_records) if raw_u == can_u)

        rows.append(
            {
                "drug": cohort,
                "islet": islet,
                "n_rows": len(canon_records),
                "n_slow_removed": len(slow_set),
                "n_nonempty": n_nonempty,
                "equal_to_fast_non_slow": equal_rows,
                "slow_indices_1based": str(sorted(slow_set)),
            }
        )
        diag["islets"] += 1
        diag["raw_rows"] += len(raw_records)
        diag["slow_removed"] += len(slow_set)
        diag["rows"] += len(canon_records)
        diag["nonempty"] += n_nonempty
        diag["equal"] += equal_rows
        diag["origin_equal"] += origin_equal
    return rows, diag


def render_manifest(rows: list[dict]) -> bytes:
    """Render the manifest with CRLF line endings exactly as shipped."""
    buf = io.StringIO(newline="")
    writer = csv.writer(buf, lineterminator="\r\n")
    writer.writerow(COLUMNS)
    for row in rows:
        writer.writerow([row[c] for c in COLUMNS])
    return buf.getvalue().encode("utf-8")


def parse_args(argv=None) -> argparse.Namespace:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", type=Path, default=ROOT, help="Package root (default: inferred Simplified_Code_SI).")
    ap.add_argument("--output", type=Path, default=None, help="Output CSV path (default: Figure_2/results/tables path).")
    ap.add_argument("--check", action="store_true", help="Verify the existing output is byte-identical; write nothing.")
    ap.add_argument("--strict-slow-files", action="store_true", help="Fail if any islet lacks slow_seg.mat.")
    return ap.parse_args(argv)


def main(argv=None) -> int:
    args = parse_args(argv)
    root = Path(args.root).resolve()
    out = Path(args.output).resolve() if args.output else root / "Figure_2" / "results" / "tables" / "fig2_radial_fast_input_manifest.csv"
    rows, diag = build_rows(root, strict_slow_files=args.strict_slow_files)
    payload = render_manifest(rows)

    if args.check:
        if not out.is_file():
            print(f"FAIL missing manifest: {out}")
            return 1
        ok = out.read_bytes() == payload
        print(f"{'PASS' if ok else 'FAIL'} {out}")
        if not ok:
            print(f"  existing bytes={out.stat().st_size}, regenerated bytes={len(payload)}")
        return 0 if ok else 1

    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_bytes(payload)
    print(f"wrote {out} ({len(rows)} rows, {len(COLUMNS)} cols)")

    for row in rows:
        print(
            f"{row['drug']:3s} {row['islet']:10s} n_rows={row['n_rows']:3d} "
            f"n_slow_removed={row['n_slow_removed']:2d} n_nonempty={row['n_nonempty']:3d} "
            f"equal_to_fast_non_slow={row['equal_to_fast_non_slow']:3d} "
            f"slow_indices_1based={row['slow_indices_1based']}"
        )
    print(
        f"totals: islets={diag['islets']} raw_rows={diag['raw_rows']} slow_removed={diag['slow_removed']} "
        f"rows={diag['rows']} nonempty={diag['nonempty']} equal_to_fast_non_slow={diag['equal']}"
    )
    if diag["missing_slow"]:
        print(
            "missing slow_seg.mat in package raw_data (treated as no slow rows; raw/canonical row counts agree): "
            + ", ".join(diag["missing_slow"])
        )
    print(
        "note: the shipped minimal raw_data copy reproduces the raw row counts, slow flags and "
        "empty/non-empty wave positions of the canonical fast-only inputs; "
        f"literal wave-origin cell unions match for {diag['origin_equal']}/{diag['rows']} rows. "
        "equal_to_fast_non_slow is the row-level alignment verified inside this package."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
