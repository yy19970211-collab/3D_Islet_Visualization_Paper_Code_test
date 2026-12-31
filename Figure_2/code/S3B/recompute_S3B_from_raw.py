#!/usr/bin/env python3
"""Recompute the S3B correlation matrix from the shipped raw ROI-mean CSVs.

This is the canonical S3B upstream step.  It is self-contained inside the
package: all inputs and outputs are paths below Simplified_Code_SI.

Inputs
------
* ``Figure_2/data/s3b_islet_manifest.csv``: the 22 islets with ``if22 == 1``
  define the S3B cohort.
* ``Figure_2/data/S3B/S3B_measured_intensities/``:
  466 per-z-plane ROI-mean intensity CSVs for those 22 islets, plus
  ``S3B_measured_intensities_manifest.csv`` with file SHA-256 values.
* Each CSV has a ``Mean`` column of 3 equal-length channel blocks in the order
  tdTomato, IF-SST, IF-GCG.

Rule
----
For each z-plane CSV:

1. Split the Mean column into three equal blocks (tdTomato, IF-SST, IF-GCG).
2. If any channel block contains a NaN, drop the **whole z-plane**.  Do not
   delete individual ROI rows and do not retain the other channels of that
   z-plane.
3. Otherwise retain all ROI-mean rows of that z-plane.

For each islet, concatenate the retained ROI means channel by channel across
its z-planes and compute three Pearson correlations:
Tdt-SST, Tdt-GCG, SST-GCG.  The 22 islets are ordered CYN (10, name-sorted)
then GCG (12, name-sorted), matching the existing 3x22 matrix layout.

Outputs
-------
* ``Sfigure_3/results/tables/overlap_correlation.xlsx`` (3x22 numeric matrix, no header)
* ``Sfigure_3/results/tables/S3B_per_islet_correlations.csv`` (labelled 3x22 table)
* ``Sfigure_3/results/tables/S3B_raw_calculation_qc.csv`` (per islet)
* ``Sfigure_3/results/tables/S3B_raw_frame_audit.csv`` (per raw CSV)
* ``Sfigure_3/results/tables/S3B_raw_calculation_summary.json``

Use ``--check`` to recompute in memory and compare with the existing released
outputs without writing anything.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
FIG2 = HERE.parents[2]
ROOT = FIG2.parent
RAW = FIG2 / "data" / "S3B" / "S3B_measured_intensities"
RAW_MANIFEST = RAW / "S3B_measured_intensities_manifest.csv"
COHORT_MANIFEST = FIG2 / "data" / "s3b_islet_manifest.csv"
ALL_TABLES = FIG2 / "Sfigure_3" / "results" / "tables"
MATRIX_XLSX = ALL_TABLES / "overlap_correlation.xlsx"
PER_ISLET_CSV = ALL_TABLES / "S3B_per_islet_correlations.csv"
QC_ISLET = ALL_TABLES / "S3B_raw_calculation_qc.csv"
QC_FRAME = ALL_TABLES / "S3B_raw_frame_audit.csv"
QC_SUMMARY = ALL_TABLES / "S3B_raw_calculation_summary.json"

PAIRS = ["Tdt-SST", "Tdt-GCG", "SST-GCG"]
PAIR_INDEX = [(0, 1), (0, 2), (1, 2)]
COHORT_ORDER = ["CYN", "GCG"]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_manifest() -> tuple[pd.DataFrame, dict[str, list[str]], list[str]]:
    cm = pd.read_csv(COHORT_MANIFEST)
    expected_cols = {"cohort", "raw_islet", "if22"}
    missing = expected_cols - set(cm.columns)
    if missing:
        raise SystemExit(f"cohort_manifest.csv is missing columns: {sorted(missing)}")
    if22 = cm[pd.to_numeric(cm["if22"], errors="coerce").fillna(0).astype(int) == 1]
    expected = {
        cohort: sorted(if22.loc[if22["cohort"] == cohort, "raw_islet"].astype(str).tolist())
        for cohort in COHORT_ORDER
    }
    if {k: len(v) for k, v in expected.items()} != {"CYN": 10, "GCG": 12}:
        raise SystemExit(f"unexpected IF22 cohort sizes: { {k: len(v) for k, v in expected.items()} }")

    manifest = pd.read_csv(RAW_MANIFEST, dtype={"frame_id": str})
    required = {
        "cohort", "islet", "z_order", "frame_id", "file", "bytes",
        "sha256", "n_rois", "n_nan_rows",
    }
    missing = required - set(manifest.columns)
    if missing:
        raise SystemExit(f"{RAW_MANIFEST.name} is missing columns: {sorted(missing)}")
    if len(manifest) != 466:
        raise SystemExit(f"expected 466 raw CSV rows in manifest, found {len(manifest)}")
    raw_islets = {
        cohort: sorted(manifest.loc[manifest["cohort"] == cohort, "islet"].astype(str).unique().tolist())
        for cohort in COHORT_ORDER
    }
    if raw_islets != expected:
        raise SystemExit(
            "S3B raw islet set does not match cohort_manifest if22==1; "
            f"raw={raw_islets}, expected={expected}"
        )
    dup = manifest.duplicated(["cohort", "islet", "z_order"], keep=False)
    if dup.any():
        raise SystemExit("duplicate cohort/islet/z_order rows in raw manifest")
    cols = [
        f"{cohort}_{islet}"
        for cohort in COHORT_ORDER
        for islet in expected[cohort]
    ]
    return manifest, expected, cols


def compute() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, dict]:
    manifest, expected, cols = load_manifest()
    matrix = np.empty((3, len(cols)), dtype=float)
    qc_rows: list[dict] = []
    frame_rows: list[dict] = []
    dropped_total = 0
    used_total = 0

    c = 0
    for cohort in COHORT_ORDER:
        for islet in expected[cohort]:
            sub = manifest[
                (manifest["cohort"] == cohort) & (manifest["islet"] == islet)
            ].sort_values("z_order")
            chans: list[list[np.ndarray]] = [[], [], []]
            dropped: list[str] = []
            used = 0
            roi_rows = 0
            for row in sub.itertuples(index=False):
                rel = str(row.file)
                path = RAW / rel
                if not path.is_file():
                    raise SystemExit(f"raw CSV missing for manifest row: {rel}")
                actual_sha = sha256_file(path)
                if actual_sha != str(row.sha256) or path.stat().st_size != int(row.bytes):
                    raise SystemExit(f"raw CSV does not match manifest bytes/SHA-256: {rel}")
                mean_col = pd.read_csv(path)
                if "Mean" not in mean_col.columns:
                    raise SystemExit(f"CSV has no Mean column: {rel}")
                vals = pd.to_numeric(mean_col["Mean"], errors="coerce").to_numpy(float)
                if len(vals) != int(row.n_rois) * 3:
                    raise SystemExit(
                        f"unexpected Mean length in {rel}: {len(vals)} rows, "
                        f"manifest n_rois={row.n_rois}"
                    )
                n_rois = int(row.n_rois)
                blocks = [vals[i * n_rois:(i + 1) * n_rois] for i in range(3)]
                nan_blocks = int(sum(bool(np.isnan(b).any()) for b in blocks))
                nan_values = int(np.isnan(vals).sum())
                if nan_blocks != int(row.n_nan_rows):
                    raise SystemExit(
                        f"NaN count mismatch for {rel}: computed {nan_blocks} "
                        f"blocks, manifest {row.n_nan_rows}"
                    )
                is_used = nan_blocks == 0
                frame_rows.append({
                    "cohort": cohort,
                    "islet": islet,
                    "z_order": int(row.z_order),
                    "frame_id": str(row.frame_id),
                    "file": rel,
                    "n_rois": n_rois,
                    "n_nan_values": nan_values,
                    "used": "yes" if is_used else "no",
                    "drop_reason": "" if is_used else "NaN in at least one channel block; whole z-plane dropped",
                })
                if not is_used:
                    dropped.append(str(row.frame_id))
                    dropped_total += 1
                    continue
                used += 1
                used_total += 1
                roi_rows += n_rois
                for i in range(3):
                    chans[i].append(blocks[i])

            if used == 0:
                raise SystemExit(f"no usable z-planes for {cohort} {islet}")
            chans = [np.concatenate(x) for x in chans]
            correlations = [
                float(np.corrcoef(chans[a], chans[b])[0, 1])
                for a, b in PAIR_INDEX
            ]
            matrix[:, c] = correlations
            c += 1
            qc_rows.append({
                "cohort": cohort,
                "islet": islet,
                "n_files": len(sub),
                "n_used": used,
                "n_dropped": len(dropped),
                "dropped_frame_ids": ";".join(dropped),
                "n_roi_rows_used": roi_rows,
                "corr_Tdt_SST": correlations[0],
                "corr_Tdt_GCG": correlations[1],
                "corr_SST_GCG": correlations[2],
            })

    assert c == len(cols) == 22
    assert used_total + dropped_total == len(manifest) == len(frame_rows) == 466
    per_islet = pd.DataFrame(matrix, index=PAIRS, columns=cols)
    per_islet.index.name = "correlation_pair"
    frame_qc = pd.DataFrame(frame_rows)
    islet_qc = pd.DataFrame(qc_rows)
    summary = {
        "analysis": "S3B signal correlation (ROI-mean intensities)",
        "panel": "FigS3B",
        "n_islets": 22,
        "cohorts": {"CYN": len(expected["CYN"]), "GCG": len(expected["GCG"])},
        "islets_by_cohort": expected,
        "column_order": cols,
        "matrix_row_order": PAIRS,
        "channel_order": ["tdTomato", "IF-SST", "IF-GCG"],
        "n_raw_csv_files": int(len(manifest)),
        "n_zplanes_used": int(used_total),
        "n_zplanes_dropped": int(dropped_total),
        "drop_rule": "drop the entire z-plane if any of its three channel blocks contains a NaN",
        "raw_manifest_sha256": sha256_file(RAW_MANIFEST),
        "cohort_manifest_sha256": sha256_file(COHORT_MANIFEST),
        "matrix_shape": [3, 22],
        "matrix_sha256": hashlib.sha256(
            np.asarray(matrix, dtype="<f8").tobytes()
        ).hexdigest(),
        "definition": "For each islet, concatenate per-z ROI-mean values channel by channel over retained z-planes, then compute Pearson correlations.",
    }
    return per_islet, matrix, islet_qc, frame_qc, summary


def write_outputs(
    per_islet: pd.DataFrame,
    matrix: np.ndarray,
    islet_qc: pd.DataFrame,
    frame_qc: pd.DataFrame,
    summary: dict,
) -> None:
    ALL_TABLES.mkdir(parents=True, exist_ok=True)
    with pd.ExcelWriter(MATRIX_XLSX, engine="openpyxl") as xw:
        pd.DataFrame(matrix).to_excel(
            xw, index=False, header=False, sheet_name="overlap_correlation"
        )
    per_islet.to_csv(PER_ISLET_CSV, encoding="utf-8-sig")
    islet_qc.to_csv(QC_ISLET, index=False, encoding="utf-8-sig")
    frame_qc.to_csv(QC_FRAME, index=False, encoding="utf-8-sig")
    QC_SUMMARY.write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )


def check_outputs(
    per_islet: pd.DataFrame,
    matrix: np.ndarray,
    islet_qc: pd.DataFrame,
    frame_qc: pd.DataFrame,
    summary: dict,
) -> list[str]:
    errors: list[str] = []
    if not MATRIX_XLSX.is_file():
        errors.append(f"missing {MATRIX_XLSX}")
    else:
        existing = pd.read_excel(MATRIX_XLSX, header=None).to_numpy(float)
        if existing.shape != (3, 22):
            errors.append(f"{MATRIX_XLSX.name} shape {existing.shape} != (3, 22)")
        elif not np.allclose(existing, matrix, rtol=0, atol=1e-12):
            errors.append(
                f"{MATRIX_XLSX.name} differs from raw recomputation "
                f"(max abs diff {np.max(np.abs(existing - matrix)):.3e})"
            )
    if not PER_ISLET_CSV.is_file():
        errors.append(f"missing {PER_ISLET_CSV}")
    else:
        existing = pd.read_csv(PER_ISLET_CSV, index_col=0)
        if list(existing.index) != PAIRS:
            errors.append(f"{PER_ISLET_CSV.name} row labels differ")
        elif list(existing.columns) != list(per_islet.columns):
            errors.append(f"{PER_ISLET_CSV.name} column labels/order differ")
        elif not np.allclose(existing.to_numpy(float), matrix, rtol=0, atol=1e-12):
            errors.append(
                f"{PER_ISLET_CSV.name} differs from raw recomputation "
                f"(max abs diff {np.max(np.abs(existing.to_numpy(float) - matrix)):.3e})"
            )
    for path, expected in [
        (QC_ISLET, islet_qc),
        (QC_FRAME, frame_qc),
    ]:
        if not path.is_file():
            errors.append(f"missing {path}")
            continue
        got = pd.read_csv(path, dtype={"frame_id": str, "dropped_frame_ids": str})
        if len(got) != len(expected):
            errors.append(f"{path.name} has {len(got)} rows, expected {len(expected)}")
        elif list(got.columns) != list(expected.columns):
            errors.append(f"{path.name} column layout differs")
    if QC_SUMMARY.is_file():
        got = json.loads(QC_SUMMARY.read_text(encoding="utf-8"))
        for key in ("n_raw_csv_files", "n_zplanes_used", "n_zplanes_dropped", "matrix_shape"):
            if got.get(key) != summary[key]:
                errors.append(f"{QC_SUMMARY.name} {key}: {got.get(key)} != {summary[key]}")
    else:
        errors.append(f"missing {QC_SUMMARY}")
    return errors


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--check", action="store_true",
        help="recompute in memory and compare with the existing release outputs; write nothing",
    )
    args = parser.parse_args(argv)
    per_islet, matrix, islet_qc, frame_qc, summary = compute()
    if args.check:
        errors = check_outputs(per_islet, matrix, islet_qc, frame_qc, summary)
        if errors:
            print("FAIL: S3B raw recomputation does not match the release outputs")
            for e in errors:
                print(" -", e)
            return 1
        print(
            "PASS: S3B raw recomputation matches the release outputs "
            f"({summary['n_islets']} islets, {summary['n_raw_csv_files']} CSVs, "
            f"{summary['n_zplanes_used']} retained / {summary['n_zplanes_dropped']} dropped z-planes)"
        )
        return 0

    write_outputs(per_islet, matrix, islet_qc, frame_qc, summary)
    print(
        f"Wrote S3B raw-derived matrix for {summary['n_islets']} islets "
        f"({summary['n_zplanes_used']} retained, {summary['n_zplanes_dropped']} dropped z-planes)"
    )
    print(f"  {MATRIX_XLSX}")
    print(f"  {PER_ISLET_CSV}")
    print(f"  {QC_ISLET}")
    print(f"  {QC_FRAME}")
    print(f"  {QC_SUMMARY}")
    print("Medians:", [round(float(x), 6) for x in np.median(matrix, axis=1)])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
