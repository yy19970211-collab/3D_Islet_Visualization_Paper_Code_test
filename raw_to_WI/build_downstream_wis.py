#!/usr/bin/env python3
"""Bridge automatic wave-origin (WI) outputs to the downstream figure inputs.

This is the conversion step between ``raw_to_WI`` outputs (raw wave-origin
files that still contain manually flagged slow oscillations) and the slow-free
WI inputs consumed by the Figure 2D, Figure 4 and S7 analyses.

The bridge performs only the documented downstream transformations:

* GCG / CYN baseline and drug WIs
  - ``Fig2D``: remove the rows flagged in ``slow_seg.mat`` from
    ``10G_1_round_rlt.mat`` and write ``wave_origins_rlt.mat`` in the
    downstream 3-column record format ``[origin clusters, mean path, third
    array]``.  Row order and any "no wave detected" (empty-origin) rows are
    preserved.
  - ``Fig4``: use the slow-free records with non-empty origin **and** non-empty
    path and write 0-based, sorted origin unions to ``waves_10G`` and
    ``waves_drug``.  ``--template-root`` supplies the per-islet metadata
    arrays ``posi``, ``delta`` and ``drug_cond``; the bridge replaces only the
    wave lists.  CYN ``Islet_4_2`` is part of the 22-IF Figure 2D input but is
    not in the drug cohort, so no Figure 4 file is written for it.
  - ``only_3D`` extraction outputs have no ``slow_seg.mat``; their slow-like
    records are the records with an empty mean path, and they are excluded
    from the Figure 4 wave lists.  "No wave" rows with an empty origin are also
    excluded from the Figure 4 wave lists.

* Ablation WIs
  - Keep the raw row order and replace the manually flagged slow rows with
    empty records.  Slow flags come from
    ``<islet>/segfeature/slowse10G1.mat`` and ``slowse10Gabla.mat`` when
    available (otherwise from the shape convention: non-empty origin with an
    empty mean path).
  - Recompute ``10G_1_round_all_ori.mat`` and ``10G_abla_all_ori.mat`` as
    ``[occurrences, cell]`` tables sorted by descending occurrences then
    ascending cell index.

The third Figure 2D array (the wave-group proportion vector) is not present in
the raw ``*_rlt.mat`` exports.  When a Figure 2D template is available and its
slow-free origin list and path shapes match the bridged rows row-for-row, the
template's ``mean path`` and third array are carried over so that the bridged
file is canonical-compatible.  Otherwise the path is taken from the raw WI and
the third field is left empty; downstream K-score reads only the origin field
(``ev[0]``).  Figure 4 metadata (``posi``, ``delta``, ``drug_cond``) always
comes from the template, because those arrays are independent of wave
segmentation.

No canonical downstream file is modified unless ``--apply`` is passed.  The
default mode writes a bridge tree under ``--out-root`` only.  ``--verify``
compares an in-memory bridge build against the canonical downstream files and
writes nothing.

``--apply`` is transactional: every existing target is backed up into a fresh
``run_<UTC-timestamp>/`` directory under ``--backup-dir`` (an earlier backup is
never overwritten), all new payloads are staged before any target is replaced,
and a failure rolls back the targets already replaced.  Use ``--restore`` to put
back the most recent apply (or a named backup run); the backup manifest records
the SHA-256 of every file before and after the apply.

``--verify`` without ``--raw-root``/``--smoke`` reads ``<package>/rerun_WIs`` from a
full extraction.  In this GitHub subset (``raw_data/`` excluded), use
``--smoke --verify`` against the bundled ``rerun_WIs_smoke/`` outputs.

Layouts
-------
Package layout (default)::

    <package>/rerun_WIs/GCG/<islet>/
    <package>/rerun_WIs/CYN/<islet>/
    <package>/rerun_WIs/ablation/<islet>/
    <package>/raw_data/ablation/DTG_ablation_Interagted/<islet>/segfeature/

Canonical raw layout (read-only test / archive)::

    <Data_Manuscript>/3D_All_Data_GCG/Fast_wave_WI/<islet>/
    <Data_Manuscript>/3D_All_Data_CYN/Fast_wave_WI_CYN/<islet>/
    <Data_Manuscript>/3D_All_Data_Ablation/DTG_wave_origin_calculation/<islet>/
    <Data_Manuscript>/3D_All_Data_Ablation/DTG_ablation_Interagted/<islet>/segfeature/

Use ``--raw-root`` for the package layout, or pass the three explicit roots
``--gcg-root``, ``--cyn-root`` and ``--ablation-root``.  The script also
auto-detects the canonical layout when ``--raw-root`` points at a
``Data_Manuscript`` directory.

Examples
--------
Build a bridge tree from a full raw-WI rerun::

    python raw_to_WI/build_downstream_wis.py

Verify the bridge against the canonical downstream files without writing::

    python raw_to_WI/build_downstream_wis.py --verify

Build from the bundled smoke outputs and verify the three smoke islets::

    python raw_to_WI/build_downstream_wis.py --smoke \
        --out-root rerun_downstream_smoke
    python raw_to_WI/build_downstream_wis.py --smoke --verify

Bridge the canonical raw archive for inspection::

    python raw_to_WI/build_downstream_wis.py \
        --gcg-root <Data_Manuscript>/3D_All_Data_GCG/Fast_wave_WI \
        --cyn-root <Data_Manuscript>/3D_All_Data_CYN/Fast_wave_WI_CYN \
        --ablation-root <Data_Manuscript>/3D_All_Data_Ablation/DTG_wave_origin_calculation \
        --out-root rerun_downstream

Explicitly overwrite the canonical downstream WI inputs (opt-in)::

    python raw_to_WI/build_downstream_wis.py --apply

Restore the most recent apply (the latest applied run under the backup root)::

    python raw_to_WI/build_downstream_wis.py --restore

Restore a specific apply run::

    python raw_to_WI/build_downstream_wis.py --restore rerun_downstream_apply_backup/run_20261219T193831123456Z
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import shutil
import sys
from collections import Counter
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable, Iterator

import numpy as np
import scipy.io as sio

# ---------------------------------------------------------------------------
# Package paths and fixed downstream layout
# ---------------------------------------------------------------------------
HERE = Path(__file__).resolve().parent
PACKAGE_ROOT = HERE.parent

FIG2D_REL = Path("Figure_2") / "data" / "Figure_2D" / "data"
FIG4_REL = Path("Figure_4") / "data" / "4E_4F_S9_S10_S11" / "data"
S7_REL = Path("Figure_3") / "Sfigure_7" / "data" / "machine" / "data"

SMOKE_KEYS = (("GCG", "Islet_1_1"), ("CYN", "Islet_4_2"), ("ablation", "Islet_1_1"))
ABLATION_PHASES = (
    ("10G", "10G_1_round_rlt.mat", "10G_1_round_all_ori.mat", "slowse10G1.mat", "testmean10G1.mat"),
    ("abla", "10G_abla_rlt.mat", "10G_abla_all_ori.mat", "slowse10Gabla.mat", "testmean10Gabla.mat"),
)
GCG_CYN_PHASES = (
    ("10G", "10G_1_round_rlt.mat", 0, "testmean10G1.mat"),
    ("drug", "10G_glucagon_rlt.mat", 1, "testmean10Gglucagon.mat"),
)
IF_SUBCOHORTS = {"GCG_Finalized", "CYN_IF"}
ONLY3D_SUBCOHORTS = {"GCG_only3D", "CYN_only3D"}


class BridgeError(Exception):
    """A deterministic, user-facing bridge error."""


# ---------------------------------------------------------------------------
# MAT / origin helpers
# ---------------------------------------------------------------------------
def _load_expression(path: Path) -> np.ndarray | None:
    """Load the single exported cell array from a pipeline .mat file.

    Returns ``None`` for an empty MAT file (no variables), which is how some
    empty slow-flag exports are stored.
    """
    try:
        mat = sio.loadmat(str(path))
    except Exception as exc:  # pragma: no cover - defensive
        raise BridgeError(f"could not read MAT file {path}: {exc}") from exc
    keys = [k for k in mat if not k.startswith("__")]
    if not keys:
        return None
    for key in ("Expression1", "wave_origins_rlt", "wave_origins"):
        if key in mat:
            return mat[key]
    return mat[keys[0]]


def _iter_record_fields(rlt: Any) -> Iterator[list[Any]]:
    """Yield each record of a Mathematica-exported cell array as field values.

    Mathematica exports ragged records either as an ``(N, 2)`` cell array whose
    rows are the record fields or as a 1-D cell array whose elements are the
    record field lists.  Multi-cluster fast waves can be flattened inside a
    record (all origin clusters followed by all path rows).
    """
    arr = np.asarray(rlt)
    if arr.dtype != object:
        raise BridgeError(
            "expected a MAT cell array of wave records, got "
            f"dtype={arr.dtype}, shape={arr.shape}"
        )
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
        raise BridgeError(f"unsupported wave-record array shape {arr.shape}")


def _origin_clusters(value: Any) -> list[np.ndarray]:
    """Return the origin clusters (1-D int arrays, 1-based cells) in a field."""
    a = np.asarray(value)
    if a.size == 0:
        return []
    if a.dtype == object:
        out: list[np.ndarray] = []
        for item in a.ravel():
            out.extend(_origin_clusters(item))
        return out
    if a.dtype.kind in "iu":
        return [np.ravel(a).astype(np.int64)]
    # Float arrays in records are paths, the third Figure 2D array, or
    # slow-wave diagnostic matrices; float empty arrays are empty origins.
    return []


def _record_origin_clusters(fields: Iterable[Any]) -> list[np.ndarray]:
    """Collect all origin clusters from a record's flattened field list."""
    clusters: list[np.ndarray] = []
    for f in fields:
        a = np.asarray(f)
        if a.size == 0:
            continue
        if a.dtype == object:
            clusters.extend(_origin_clusters(a))
        elif a.dtype.kind in "iu":
            clusters.append(np.ravel(a).astype(np.int64))
    return [c for c in clusters if c.size]


def origin_union_1based(clusters: Iterable[np.ndarray]) -> list[int]:
    return sorted({int(v) for c in clusters for v in np.ravel(c)})


def _empty_path() -> np.ndarray:
    return np.zeros((0, 0), dtype=np.float64)


def _as_path(a: Any) -> np.ndarray | None:
    """Interpret a float field as a path matrix (N, 3); empty path is (0, 0)."""
    arr = np.asarray(a)
    if arr.dtype.kind != "f" and arr.size != 0:
        return None
    if arr.size == 0:
        return _empty_path()
    if arr.ndim == 2 and arr.shape[1] == 3:
        return arr.astype(np.float64, copy=False)
    if arr.ndim == 1 and arr.size == 3:
        return arr.reshape(1, 3).astype(np.float64, copy=False)
    return None


def _raw_record_path(fields: list[Any]) -> np.ndarray | None:
    """Extract the mean path from a raw record's flattened field list."""
    # Normal [origin, path] record (also the slow 4-field record whose second
    # field is the path and whose remaining fields are diagnostic matrices).
    if len(fields) >= 2:
        p = _as_path(fields[1])
        if p is not None:
            return p
    # Flattened multi-cluster fast record: all origin clusters (integer
    # fields) precede all path rows (1-D float fields of length 3).
    rows = []
    for f in fields:
        a = np.asarray(f)
        if a.dtype.kind == "f" and a.size and a.ndim == 1 and a.size == 3:
            rows.append(a.reshape(1, 3))
    if rows:
        return np.vstack(rows).astype(np.float64)
    # A single 2-D path field in a non-standard field position.
    candidates = []
    for f in fields:
        a = np.asarray(f)
        if a.dtype.kind == "f" and a.size and a.ndim == 2 and a.shape[1] == 3:
            candidates.append(a)
    if len(candidates) == 1:
        return candidates[0].astype(np.float64)
    return None


def _canonical_record_path(fields: list[Any]) -> np.ndarray:
    if len(fields) < 2:
        raise BridgeError("canonical record has fewer than two fields")
    p = _as_path(fields[1])
    if p is None:
        raise BridgeError(f"canonical path field has unsupported shape {np.asarray(fields[1]).shape}")
    return p


@dataclass
class RawRecord:
    origins: list[np.ndarray]
    path: np.ndarray

    @property
    def origin_union(self) -> list[int]:
        return origin_union_1based(self.origins)

    @property
    def has_origin(self) -> bool:
        return bool(self.origins)

    @property
    def has_path(self) -> bool:
        return self.path.size > 0


@dataclass
class CanonicalFig2DRecord:
    origins: list[np.ndarray]
    path: np.ndarray
    third: np.ndarray | None

    @property
    def origin_union(self) -> list[int]:
        return origin_union_1based(self.origins)


def decode_raw_records(rlt: Any, label: str) -> list[RawRecord]:
    out: list[RawRecord] = []
    for row_index, fields in enumerate(_iter_record_fields(rlt), start=1):
        origins = _record_origin_clusters(fields)
        path = _raw_record_path(fields)
        if path is None:
            raise BridgeError(
                f"{label}: could not identify the mean path in record {row_index}; "
                f"fields={[f'{np.asarray(f).dtype.kind}{np.asarray(f).shape}' for f in fields]}"
            )
        if any(int(v) < 1 for c in origins for v in np.ravel(c)):
            raise BridgeError(f"{label}: record {row_index} contains a non-positive origin cell index")
        out.append(RawRecord(origins, path))
    return out


def decode_canonical_rlt(rlt: Any, label: str) -> list[RawRecord]:
    out: list[RawRecord] = []
    for row_index, fields in enumerate(_iter_record_fields(rlt), start=1):
        origins = _record_origin_clusters(fields)
        path = _canonical_record_path(fields)
        out.append(RawRecord(origins, path))
    return out


def decode_canonical_fig2d(rlt: Any, label: str) -> list[CanonicalFig2DRecord]:
    out: list[CanonicalFig2DRecord] = []
    for row_index, fields in enumerate(_iter_record_fields(rlt), start=1):
        origins = _record_origin_clusters(fields)
        path = _canonical_record_path(fields)
        third = np.asarray(fields[2]) if len(fields) >= 3 else None
        out.append(CanonicalFig2DRecord(origins, path, third))
    return out


def encode_origin_field(clusters: list[np.ndarray]) -> np.ndarray:
    """Encode origin clusters in the canonical downstream cell layout."""
    clean = [np.ravel(c).astype(np.int64) for c in clusters if np.ravel(c).size]
    if not clean:
        return np.zeros((0, 0), dtype=np.float64)
    dtype = np.uint16 if max(int(v) for c in clean for v in c) <= np.iinfo(np.uint16).max else np.uint32
    if len(clean) == 1:
        return clean[0].astype(dtype).reshape(1, -1)
    arr = np.empty((1, len(clean)), dtype=object)
    for j, c in enumerate(clean):
        arr[0, j] = c.astype(dtype).reshape(1, -1)
    return arr


def encode_records(rows: list[list[Any]]) -> np.ndarray:
    if not rows:
        return np.empty((0, 0), dtype=object)
    ncols = len(rows[0])
    if any(len(r) != ncols for r in rows):
        raise BridgeError("internal error: inconsistent record widths")
    arr = np.empty((len(rows), ncols), dtype=object)
    for i, row in enumerate(rows):
        for j, value in enumerate(row):
            arr[i, j] = value
    return arr


def build_origin_table(records: list[RawRecord]) -> np.ndarray:
    counts: Counter[int] = Counter()
    for rec in records:
        for c in rec.origins:
            counts.update(int(v) for v in np.ravel(c))
    rows = sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))
    return np.array([[n, cell] for cell, n in rows], dtype=np.uint16)


# ---------------------------------------------------------------------------
# slow-flag parsing
# ---------------------------------------------------------------------------
def _int_values(x: Any) -> list[int]:
    a = np.asarray(x)
    if a.size == 0:
        return []
    if a.dtype == object:
        out: list[int] = []
        for item in a.ravel():
            out.extend(_int_values(item))
        return out
    return [int(v) for v in np.ravel(a)]


def parse_slow_seg(path: Path, label: str) -> tuple[list[int], list[int]]:
    """Return (10G slow rows, drug slow rows) from a GCG/CYN slow_seg.mat.

    Handles missing files (only_3D), empty MAT files, numeric 2-row arrays,
    and ragged 2-element object arrays.  Indices are 1-based row numbers.
    """
    if not path.is_file():
        return [], []
    var = _load_expression(path)
    if var is None:
        return [], []
    a = np.asarray(var)
    if a.size == 0:
        return [], []
    if a.dtype == object:
        if a.ndim == 2 and a.shape[0] == 2:
            first = sorted({v for j in range(a.shape[1]) for v in _int_values(a[0, j])})
            second = sorted({v for j in range(a.shape[1]) for v in _int_values(a[1, j])})
            return first, second
        if a.ndim == 1 and a.shape[0] >= 2:
            return sorted(set(_int_values(a[0]))), sorted(set(_int_values(a[1])))
        flat = sorted(set(_int_values(a)))
        return flat, []
    if a.ndim == 2 and a.shape[0] == 2:
        return sorted(set(_int_values(a[0]))), sorted(set(_int_values(a[1])))
    if a.ndim == 1 and a.shape[0] == 2:
        # Ambiguous singleton export; treat as two scalar slow ids rather than
        # a two-element slow list.
        return [int(a[0])], [int(a[1])]
    return sorted(set(_int_values(a))), []


def parse_single_slow_file(path: Path) -> list[int]:
    if not path.is_file():
        return []
    var = _load_expression(path)
    if var is None:
        return []
    return sorted(set(_int_values(var)))


def validate_slow_indices(slow: list[int], n_rows: int, label: str) -> None:
    bad = [i for i in slow if i < 1 or i > n_rows]
    if bad:
        raise BridgeError(f"{label}: slow indices out of range 1..{n_rows}: {bad}")


def testmean_row_counts(path: Path) -> tuple[int, int] | None:
    """Best-effort row counts of testmean.mat; returns None when not readable."""
    if not path.is_file():
        return None
    try:
        var = _load_expression(path)
    except BridgeError:
        return None
    if var is None:
        return None
    a = np.asarray(var)
    if a.size == 0:
        return None
    try:
        if a.dtype == object and a.ndim == 1 and a.shape[0] >= 2:
            return int(np.asarray(a[0]).shape[0]), int(np.asarray(a[1]).shape[0])
        if a.ndim == 2 and a.shape[0] == 2:
            return int(np.asarray(a[0]).shape[0]), int(np.asarray(a[1]).shape[0])
    except Exception:
        return None
    return None


# ---------------------------------------------------------------------------
# Build plan
# ---------------------------------------------------------------------------
@dataclass
class PlannedOutput:
    kind: str
    cohort: str
    islet: str
    subcohort: str
    relpath: Path
    payload: dict[str, Any]
    summary: dict[str, Any] = field(default_factory=dict)
    notes: list[str] = field(default_factory=list)


def _read_manifest(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise BridgeError(f"manifest not found: {path}")
    with path.open(newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))
    required = {"cohort", "subcohort", "islet", "if22", "fig4_primary", "baseline40"}
    missing = required - set(rows[0].keys() if rows else [])
    if missing:
        raise BridgeError(f"manifest is missing columns: {sorted(missing)}")
    keys = [(r["cohort"], r["islet"]) for r in rows]
    if len(keys) != len(set(keys)):
        raise BridgeError("manifest contains duplicate (cohort, islet) rows")
    return rows


def _select_islets(
    manifest: list[dict[str, str]],
    smoke: bool,
    cohort_filter: str,
    islet_filter: str | None,
) -> list[dict[str, str]]:
    manifest_keys = {(r["cohort"], r["islet"]) for r in manifest}
    manifest_islets = {r["islet"] for r in manifest}
    selected = list(manifest)
    if smoke:
        smoke_set = set(SMOKE_KEYS)
        selected = [r for r in selected if (r["cohort"], r["islet"]) in smoke_set]
    if cohort_filter != "all":
        selected = [r for r in selected if r["cohort"] == cohort_filter]
    if islet_filter:
        selectors = [s.strip() for s in islet_filter.split(",") if s.strip()]
        wanted_pairs: set[tuple[str, str]] = set()
        wanted_names: set[str] = set()
        unknown: list[str] = []
        for s in selectors:
            if ":" in s:
                c, i = s.split(":", 1)
                if (c, i) not in manifest_keys:
                    unknown.append(s)
                else:
                    wanted_pairs.add((c, i))
            else:
                if s not in manifest_islets:
                    unknown.append(s)
                else:
                    wanted_names.add(s)
        if unknown:
            raise BridgeError(f"unknown islet selector(s): {unknown}")
        selected = [
            r
            for r in selected
            if (r["cohort"], r["islet"]) in wanted_pairs or r["islet"] in wanted_names
        ]
    if not selected:
        raise BridgeError("no islets matched the requested selection")
    return selected


def _resolve_raw_roots(args: argparse.Namespace) -> dict[str, Path]:
    raw_root = Path(args.raw_root).expanduser().resolve() if args.raw_root else None
    if raw_root is None:
        if args.smoke:
            smoke_root = PACKAGE_ROOT / "rerun_WIs_smoke"
            raw_root = smoke_root if smoke_root.is_dir() else PACKAGE_ROOT / "rerun_WIs"
        else:
            raw_root = PACKAGE_ROOT / "rerun_WIs"

    def explicit(value: str | None) -> Path | None:
        return Path(value).expanduser().resolve() if value else None

    gcg = explicit(args.gcg_root)
    cyn = explicit(args.cyn_root)
    abl = explicit(args.ablation_root)

    if gcg is None and (raw_root / "GCG").is_dir():
        gcg = raw_root / "GCG"
    if cyn is None and (raw_root / "CYN").is_dir():
        cyn = raw_root / "CYN"
    if abl is None and (raw_root / "ablation").is_dir():
        abl = raw_root / "ablation"
    # Canonical Data_Manuscript layout auto-detection.
    if gcg is None and (raw_root / "3D_All_Data_GCG" / "Fast_wave_WI").is_dir():
        gcg = raw_root / "3D_All_Data_GCG" / "Fast_wave_WI"
    if cyn is None and (raw_root / "3D_All_Data_CYN" / "Fast_wave_WI_CYN").is_dir():
        cyn = raw_root / "3D_All_Data_CYN" / "Fast_wave_WI_CYN"
    if abl is None and (raw_root / "3D_All_Data_Ablation" / "DTG_wave_origin_calculation").is_dir():
        abl = raw_root / "3D_All_Data_Ablation" / "DTG_wave_origin_calculation"
    return {
        "GCG": gcg or (raw_root / "GCG"),
        "CYN": cyn or (raw_root / "CYN"),
        "ablation": abl or (raw_root / "ablation"),
    }


def _resolve_ablation_slow_root(args: argparse.Namespace, raw_roots: dict[str, Path]) -> Path | None:
    if args.ablation_slow_root:
        p = Path(args.ablation_slow_root).expanduser().resolve()
        if not p.is_dir():
            raise BridgeError(f"--ablation-slow-root is not a directory: {p}")
        return p
    candidates = [
        raw_roots["ablation"].parent / "DTG_ablation_Interagted",
        raw_roots["ablation"].parent.parent / "raw_data" / "ablation" / "DTG_ablation_Interagted",
        PACKAGE_ROOT / "raw_data" / "ablation" / "DTG_ablation_Interagted",
    ]
    for c in candidates:
        if c.is_dir():
            return c
    return None


def _require_raw_root(roots: dict[str, Path], selected: list[dict[str, str]]) -> None:
    for cohort in ("GCG", "CYN", "ablation"):
        if any(r["cohort"] == cohort for r in selected):
            root = roots[cohort]
            if not root.is_dir():
                raise BridgeError(
                    f"raw WI root for {cohort} not found: {root}. Provide --raw-root or "
                    f"--{cohort.lower()}-root."
                )


def _build_gcg_cyn(
    args: argparse.Namespace,
    selected: list[dict[str, str]],
    raw_roots: dict[str, Path],
    template_root: Path,
) -> tuple[list[PlannedOutput], list[dict[str, Any]]]:
    outputs: list[PlannedOutput] = []
    summaries: list[dict[str, Any]] = []
    fig2d_islets = {
        (r["cohort"], r["islet"])
        for r in selected
        if r["cohort"] in ("GCG", "CYN")
        and (r["if22"] == "1" or (args.fig2d_all_baseline and r["baseline40"] == "1"))
    }
    fig4_islets = {
        (r["cohort"], r["islet"])
        for r in selected
        if r["cohort"] in ("GCG", "CYN") and r["fig4_primary"] == "1"
    }

    for row in selected:
        cohort, islet, subcohort = row["cohort"], row["islet"], row["subcohort"]
        if cohort not in ("GCG", "CYN"):
            continue
        is_if = subcohort in IF_SUBCOHORTS
        is_only3d = subcohort in ONLY3D_SUBCOHORTS
        if not is_if and not is_only3d:
            raise BridgeError(f"unexpected subcohort {subcohort!r} for {cohort}/{islet}")
        raw_dir = raw_roots[cohort] / islet
        rlt10_path = raw_dir / "10G_1_round_rlt.mat"
        rltdrug_path = raw_dir / "10G_glucagon_rlt.mat"
        slow_path = raw_dir / "slow_seg.mat"
        need_fig2d = (cohort, islet) in fig2d_islets
        need_fig4 = (cohort, islet) in fig4_islets
        if not rlt10_path.is_file():
            raise BridgeError(f"missing raw WI file: {rlt10_path}")
        if need_fig4 and not rltdrug_path.is_file():
            raise BridgeError(f"missing raw WI file: {rltdrug_path}")

        rlt10 = _load_expression(rlt10_path)
        if rlt10 is None:
            raise BridgeError(f"empty raw WI file: {rlt10_path}")
        records10 = decode_raw_records(rlt10, f"{cohort}/{islet}/10G")
        records_drug: list[RawRecord] | None = None
        if rltdrug_path.is_file():
            rltdrug = _load_expression(rltdrug_path)
            if rltdrug is not None:
                records_drug = decode_raw_records(rltdrug, f"{cohort}/{islet}/drug")

        # Slow flags: authoritative manual list when slow_seg.mat is present
        # (including an empty/no-variable file); only_3D islets have no file.
        if slow_path.is_file():
            slow10, slow_drug = parse_slow_seg(slow_path, f"{cohort}/{islet}")
            slow_source = "slow_seg"
        elif is_if:
            raise BridgeError(
                f"{cohort}/{islet}: slow_seg.mat is missing for an IF/Finalized islet; "
                "cannot determine slow-wave exclusions"
            )
        else:
            slow10, slow_drug = [], []
            slow_source = "only3D_path_empty"
        validate_slow_indices(slow10, len(records10), f"{cohort}/{islet}/10G")
        if records_drug is not None:
            validate_slow_indices(slow_drug, len(records_drug), f"{cohort}/{islet}/drug")

        # Optional row-order sanity check against testmean.mat when present.
        tm = testmean_row_counts(raw_dir / "testmean.mat")
        if tm is not None:
            expected = (len(records10), len(records_drug) if records_drug is not None else tm[1])
            if tm[0] != expected[0] or (records_drug is not None and tm[1] != expected[1]):
                raise BridgeError(
                    f"{cohort}/{islet}: testmean rows {tm} != rlt rows {expected}; "
                    "row order cannot be guaranteed"
                )

        # ---------------- Figure 2D ----------------
        if need_fig2d:
            template_path = template_root / FIG2D_REL / cohort / islet / "wave_origins_rlt.mat"
            template_records: list[CanonicalFig2DRecord] | None = None
            if template_path.is_file():
                tvar = _load_expression(template_path)
                if tvar is not None:
                    template_records = decode_canonical_fig2d(tvar, f"template Fig2D {cohort}/{islet}")
            if is_if:
                keep_idx = [i for i in range(len(records10)) if (i + 1) not in set(slow10)]
            else:
                # Optional all-40 baseline extension: only_3D slow-like rows are
                # path-empty; they are not part of a fast wave-origin event list.
                keep_idx = [
                    i
                    for i in range(len(records10))
                    if (i + 1) not in set(slow10)
                    and records10[i].has_origin
                    and records10[i].has_path
                ]
            kept = [records10[i] for i in keep_idx]
            aligned = False
            if template_records is not None and len(template_records) == len(kept):
                aligned = all(
                    r.origin_union == t.origin_union and r.path.shape == t.path.shape
                    for r, t in zip(kept, template_records)
                )
            if aligned:
                metadata_source = "template"
            elif template_records is None:
                metadata_source = "no_template"
                if args.strict and is_if:
                    raise BridgeError(
                        f"{cohort}/{islet}: --strict requires a Figure 2D metadata template at {template_path}"
                    )
            else:
                metadata_source = "raw_fallback"
                if args.strict:
                    raise BridgeError(
                        f"{cohort}/{islet}: Figure 2D template does not align with bridged rows; "
                        "refusing to write raw-path fallback under --strict"
                    )
            out_records: list[list[Any]] = []
            for j, rec in enumerate(kept):
                origin_field = encode_origin_field(rec.origins)
                if aligned and template_records is not None:
                    path_field = np.array(template_records[j].path, dtype=np.float64, copy=True)
                    third = template_records[j].third
                    third_field = (
                        np.array(third, copy=True)
                        if third is not None
                        else np.zeros((0, 0), dtype=np.float64)
                    )
                else:
                    path_field = np.array(rec.path, dtype=np.float64, copy=True)
                    if path_field.size == 0:
                        path_field = _empty_path()
                    third_field = np.zeros((0, 0), dtype=np.float64)
                out_records.append([origin_field, path_field, third_field])
            relpath = FIG2D_REL / cohort / islet / "wave_origins_rlt.mat"
            payload = {"Expression1": encode_records(out_records)}
            outputs.append(
                PlannedOutput(
                    kind="fig2d",
                    cohort=cohort,
                    islet=islet,
                    subcohort=subcohort,
                    relpath=relpath,
                    payload=payload,
                    summary={
                        "rows_raw": len(records10),
                        "rows_out": len(kept),
                        "slow_removed": sum(1 for i in range(len(records10)) if (i + 1) in set(slow10)),
                        "metadata_source": metadata_source,
                    },
                )
            )
            summaries.append(
                {
                    "artifact": "fig2d",
                    "cohort": cohort,
                    "islet": islet,
                    "subcohort": subcohort,
                    "out_relpath": relpath.as_posix(),
                    "rows_raw": len(records10),
                    "rows_out": len(kept),
                    "removed_slow": sum(1 for i in range(len(records10)) if (i + 1) in set(slow10)),
                    "removed_empty": 0,
                    "waves_10G": len(kept),
                    "waves_drug": "",
                    "metadata_source": metadata_source,
                    "note": slow_source,
                }
            )

        # ---------------- Figure 4 ----------------
        if need_fig4:
            if records_drug is None:
                raise BridgeError(f"{cohort}/{islet}: drug WI file missing/unreadable: {rltdrug_path}")
            template_npz = template_root / FIG4_REL / cohort / f"{islet}.npz"
            if not template_npz.is_file():
                raise BridgeError(
                    f"{cohort}/{islet}: Figure 4 metadata template not found: {template_npz}. "
                    "Provide --template-root pointing at the canonical downstream tree."
                )
            with np.load(template_npz, allow_pickle=True) as z:
                for key in ("posi", "delta", "waves_10G", "waves_drug"):
                    if key not in z.files:
                        raise BridgeError(f"{template_npz}: missing required array {key!r}")
                # Preserve every non-wave array from the template.  Most files
                # carry posi/delta/drug_cond; GCG Islet_3_3 uses the legacy
                # schema (posi/delta/alpha/scaleratio/out_thr/drug_name).  The
                # bridge must not rewrite metadata for either schema.
                template_payload = {k: np.array(z[k], copy=True) for k in z.files}

            def _waves(records: list[RawRecord], slow: list[int]) -> list[np.ndarray]:
                slow_set = set(slow)
                waves: list[np.ndarray] = []
                for i, rec in enumerate(records, start=1):
                    if i in slow_set or not rec.has_origin or not rec.has_path:
                        continue
                    union = rec.origin_union
                    if union:
                        waves.append(np.asarray(sorted(v - 1 for v in union), dtype=np.int32))
                return waves

            waves10 = _waves(records10, slow10)
            waves_drug = _waves(records_drug, slow_drug)
            waves10_arr = np.empty((len(waves10),), dtype=object)
            for i, w in enumerate(waves10):
                waves10_arr[i] = w
            waves_drug_arr = np.empty((len(waves_drug),), dtype=object)
            for i, w in enumerate(waves_drug):
                waves_drug_arr[i] = w
            payload: dict[str, Any] = {}
            for key, value in template_payload.items():
                if key == "waves_10G":
                    payload[key] = waves10_arr
                elif key == "waves_drug":
                    payload[key] = waves_drug_arr
                else:
                    payload[key] = value
            payload["waves_10G"] = waves10_arr
            payload["waves_drug"] = waves_drug_arr
            relpath = FIG4_REL / cohort / f"{islet}.npz"
            outputs.append(
                PlannedOutput(
                    kind="fig4",
                    cohort=cohort,
                    islet=islet,
                    subcohort=subcohort,
                    relpath=relpath,
                    payload=payload,
                    summary={
                        "waves_10G": len(waves10),
                        "waves_drug": len(waves_drug),
                        "slow_removed": len(slow10) + len(slow_drug),
                        "metadata_source": "template",
                    },
                )
            )
            empty_removed_10 = sum(
                1
                for i, rec in enumerate(records10, start=1)
                if i not in set(slow10) and (not rec.has_origin or not rec.has_path)
            )
            empty_removed_d = sum(
                1
                for i, rec in enumerate(records_drug, start=1)
                if i not in set(slow_drug) and (not rec.has_origin or not rec.has_path)
            )
            summaries.append(
                {
                    "artifact": "fig4",
                    "cohort": cohort,
                    "islet": islet,
                    "subcohort": subcohort,
                    "out_relpath": relpath.as_posix(),
                    "rows_raw": len(records10),
                    "rows_out": f"{len(waves10)}/{len(waves_drug)}",
                    "removed_slow": len(slow10) + len(slow_drug),
                    "removed_empty": empty_removed_10 + empty_removed_d,
                    "waves_10G": len(waves10),
                    "waves_drug": len(waves_drug),
                    "metadata_source": "template"
                    if "drug_cond" in template_payload
                    else "template_legacy_schema",
                    "note": slow_source,
                }
            )

        # Record summary for islets outside the Figure 4 drug cohort (e.g. CYN Islet_4_2).
        if not need_fig4 and row["fig4_primary"] == "0" and cohort == "CYN" and islet == "Islet_4_2":
            summaries.append(
                {
                    "artifact": "fig4_skipped",
                    "cohort": cohort,
                    "islet": islet,
                    "subcohort": subcohort,
                    "out_relpath": "",
                    "rows_raw": len(records10),
                    "rows_out": "",
                    "removed_slow": len(slow10),
                    "removed_empty": 0,
                    "waves_10G": "",
                    "waves_drug": "",
                    "metadata_source": "",
                    "note": "not in the drug cohort (fig4_primary=0)",
                }
            )

    return outputs, summaries


def _build_ablation(
    args: argparse.Namespace,
    selected: list[dict[str, str]],
    raw_roots: dict[str, Path],
    slow_root: Path | None,
) -> tuple[list[PlannedOutput], list[dict[str, Any]]]:
    outputs: list[PlannedOutput] = []
    summaries: list[dict[str, Any]] = []
    for row in selected:
        if row["cohort"] != "ablation":
            continue
        islet = row["islet"]
        raw_dir = raw_roots["ablation"] / islet
        files = {}
        for phase, rlt_name, ori_name, slow_name, tm_name in ABLATION_PHASES:
            p = raw_dir / rlt_name
            if not p.is_file():
                raise BridgeError(f"missing raw ablation WI file: {p}")
            var = _load_expression(p)
            if var is None:
                raise BridgeError(f"empty raw ablation WI file: {p}")
            files[phase] = (decode_raw_records(var, f"ablation/{islet}/{phase}"), rlt_name, ori_name, slow_name, tm_name)

        # testmean row counts when segfeature is available (row-order sanity).
        if slow_root is not None:
            seg_dir = slow_root / islet / "segfeature"
            for phase, *_rest in ABLATION_PHASES:
                tm_path = seg_dir / _rest[3]
                records = files[phase][0]
                tm = testmean_row_counts(tm_path)
                if tm is not None and tm[0] != len(records):
                    raise BridgeError(
                        f"ablation/{islet}/{phase}: testmean rows {tm[0]} != rlt rows {len(records)}"
                    )

        for phase, rlt_name, ori_name, slow_name, tm_name in ABLATION_PHASES:
            records = files[phase][0]
            slow_path = (slow_root / islet / "segfeature" / slow_name) if slow_root else None
            shape_slow = {i for i, rec in enumerate(records, start=1) if rec.has_origin and not rec.has_path}
            if args.ablation_slow_source == "shape":
                slow = sorted(shape_slow)
                slow_source = "shape_inferred"
            else:
                if slow_path is not None and slow_path.is_file():
                    slow = parse_single_slow_file(slow_path)
                    slow_source = "segfeature"
                elif args.ablation_slow_source == "segfeature":
                    raise BridgeError(f"ablation/{islet}/{phase}: slow flag file missing: {slow_path}")
                else:  # auto fallback
                    slow = sorted(shape_slow)
                    slow_source = "shape_inferred"
            validate_slow_indices(slow, len(records), f"ablation/{islet}/{phase}")
            slow_set = set(slow)
            if slow_source == "segfeature" and shape_slow != slow_set:
                raise BridgeError(
                    f"ablation/{islet}/{phase}: slowse flags {sorted(slow_set)} != path-empty slow records "
                    f"{sorted(shape_slow)}; refusing to guess"
                )

            out_rows: list[list[Any]] = []
            clear_count = 0
            for i, rec in enumerate(records, start=1):
                if i in slow_set:
                    origin_field = np.zeros((0, 0), dtype=np.float64)
                    path_field = np.zeros((0, 0), dtype=np.float64)
                    clear_count += 1
                else:
                    origin_field = encode_origin_field(rec.origins)
                    path_field = np.array(rec.path, dtype=np.float64, copy=True)
                    if path_field.size == 0:
                        path_field = np.zeros((0, 0), dtype=np.float64)
                out_rows.append([origin_field, path_field])

            # Origin tables are computed from the cleared rows.
            cleared_records = []
            for i, rec in enumerate(records, start=1):
                if i in slow_set:
                    cleared_records.append(RawRecord([], np.zeros((0, 0), dtype=np.float64)))
                else:
                    cleared_records.append(rec)
            table = build_origin_table(cleared_records)
            n_waves = sum(1 for rec in cleared_records if rec.has_origin)

            rlt_rel = S7_REL / islet / rlt_name
            ori_rel = S7_REL / islet / ori_name
            outputs.append(
                PlannedOutput(
                    kind="s7_rlt",
                    cohort="ablation",
                    islet=islet,
                    subcohort=row["subcohort"],
                    relpath=rlt_rel,
                    payload={"Expression1": encode_records(out_rows)},
                    summary={
                        "phase": phase,
                        "rows_raw": len(records),
                        "rows_out": len(out_rows),
                        "slow_removed": clear_count,
                        "waves": n_waves,
                        "slow_source": slow_source,
                    },
                )
            )
            outputs.append(
                PlannedOutput(
                    kind="s7_ori",
                    cohort="ablation",
                    islet=islet,
                    subcohort=row["subcohort"],
                    relpath=ori_rel,
                    payload={"Expression1": table},
                    summary={"phase": phase, "all_ori_rows": int(table.shape[0])},
                )
            )
            summaries.append(
                {
                    "artifact": f"s7_{phase}",
                    "cohort": "ablation",
                    "islet": islet,
                    "subcohort": row["subcohort"],
                    "out_relpath": rlt_rel.as_posix(),
                    "rows_raw": len(records),
                    "rows_out": len(out_rows),
                    "removed_slow": clear_count,
                    "removed_empty": sum(
                        1 for i, rec in enumerate(records, start=1) if i not in slow_set and not rec.has_origin
                    ),
                    "waves_10G": n_waves if phase == "10G" else "",
                    "waves_drug": n_waves if phase == "abla" else "",
                    "metadata_source": slow_source,
                    "note": f"all_ori {table.shape[0]} rows",
                }
            )
    return outputs, summaries


# ---------------------------------------------------------------------------
# Writing / applying
# ---------------------------------------------------------------------------
def _write_mat(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".bridge_tmp")
    try:
        sio.savemat(str(tmp), payload)
        os.replace(tmp, path)
    finally:
        if tmp.exists():
            try:
                tmp.unlink()
            except OSError:
                pass


def _write_npz(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".bridge_tmp.npz")
    try:
        np.savez_compressed(tmp, **payload)
        os.replace(tmp, path)
    finally:
        if tmp.exists():
            try:
                tmp.unlink()
            except OSError:
                pass


def _write_outputs(out_root: Path, outputs: list[PlannedOutput]) -> None:
    for item in outputs:
        target = out_root / item.relpath
        if item.kind == "fig4":
            _write_npz(target, item.payload)
        else:
            _write_mat(target, item.payload)


def _write_summary_csv(out_root: Path, summaries: list[dict[str, Any]]) -> Path:
    path = out_root / "bridge_summary.csv"
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "artifact",
        "cohort",
        "islet",
        "subcohort",
        "out_relpath",
        "rows_raw",
        "rows_out",
        "removed_slow",
        "removed_empty",
        "waves_10G",
        "waves_drug",
        "metadata_source",
        "note",
    ]
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        for row in summaries:
            writer.writerow({k: row.get(k, "") for k in fieldnames})
    return path


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _utc_run_id() -> str:
    return datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")


def _write_json_file(path: Path, payload: dict[str, Any]) -> None:
    tmp = path.with_name(path.name + ".tmp")
    try:
        tmp.write_text(
            json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
        )
        os.replace(tmp, path)
    finally:
        if tmp.exists():
            try:
                tmp.unlink()
            except OSError:
                pass


def _safe_relpath(relpath: Path | str) -> Path:
    rel = Path(relpath)
    if rel.is_absolute() or not rel.parts or ".." in rel.parts:
        raise BridgeError(f"unsafe relative path in bridge output: {relpath}")
    return rel


def _resolve_backup_root(template_root: Path, backup_dir: str | None) -> Path:
    if backup_dir:
        return Path(backup_dir).expanduser().resolve()
    return template_root / "rerun_downstream_apply_backup"


def _new_backup_run_dir(backup_root: Path) -> Path:
    """Create a fresh, never-reused backup run directory under ``backup_root``."""
    backup_root.mkdir(parents=True, exist_ok=True)
    stem = "run_" + _utc_run_id()
    candidate = backup_root / stem
    suffix = 1
    while candidate.exists():
        suffix += 1
        candidate = backup_root / f"{stem}_{suffix}"
    candidate.mkdir(parents=False, exist_ok=False)
    (candidate / "files").mkdir(exist_ok=False)
    return candidate


def _apply_outputs(dest_root: Path, outputs: list[PlannedOutput], backup_root: Path) -> Path:
    """Apply outputs transactionally and return the new backup run directory.

    A fresh run directory is created for every apply, so repeated applies never
    overwrite the original pre-apply files.  All payloads are staged before any
    canonical target is replaced; if a write fails, every replaced target is
    restored from the backup (and files that did not exist before are removed)
    before the error is raised.
    """
    dest_root = dest_root.resolve()
    run_id = _utc_run_id()
    plans: list[tuple[PlannedOutput, Path]] = []
    seen: set[Path] = set()
    for item in outputs:
        target = dest_root / _safe_relpath(item.relpath)
        if target in seen:
            raise BridgeError(f"duplicate --apply target: {target}")
        seen.add(target)
        if not target.parent.is_dir():
            raise BridgeError(f"--apply destination directory does not exist: {target.parent}")
        if target.exists() and not target.is_file():
            raise BridgeError(f"--apply target exists but is not a regular file: {target}")
        plans.append((item, target))

    try:
        run_dir = _new_backup_run_dir(backup_root)
    except OSError as exc:
        raise BridgeError(
            f"could not create --apply backup directory under {backup_root}: {exc}"
        ) from exc

    records: list[dict[str, Any]] = []
    try:
        for item, target in plans:
            rec: dict[str, Any] = {
                "relpath": item.relpath.as_posix(),
                "kind": item.kind,
                "existed": target.is_file(),
                "backup_relpath": "",
                "bytes_before": None,
                "bytes_after": None,
                "sha256_before": "",
                "sha256_after": "",
            }
            if target.is_file():
                bdst = (run_dir / "files") / _safe_relpath(item.relpath)
                bdst.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(target, bdst)
                rec["backup_relpath"] = bdst.relative_to(run_dir).as_posix()
                rec["bytes_before"] = bdst.stat().st_size
                rec["sha256_before"] = _sha256_file(bdst)
            records.append(rec)
    except OSError as exc:
        raise BridgeError(
            f"--apply backup failed before any canonical file was changed: {exc}"
        ) from exc

    manifest: dict[str, Any] = {
        "schema": 1,
        "run_id": run_id,
        "status": "applying",
        "created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "template_root": str(dest_root),
        "backup_root": str(backup_root),
        "n_outputs": len(plans),
        "n_existing": sum(1 for r in records if r["existed"]),
        "files": records,
    }
    staged: list[Path] = []
    replaced: list[int] = []
    try:
        for index, (item, target) in enumerate(plans):
            staged_file = target.with_name(f".{target.name}.bridge_apply_{run_id}_{index}.tmp")
            staged.append(staged_file)
            if item.kind == "fig4":
                _write_npz(staged_file, item.payload)
            else:
                _write_mat(staged_file, item.payload)
            records[index]["bytes_after"] = staged_file.stat().st_size
            records[index]["sha256_after"] = _sha256_file(staged_file)
        # Record the intended change before touching targets, so an interrupted
        # apply still leaves a restorable manifest behind.
        _write_json_file(run_dir / "backup_manifest.json", manifest)
        for index, (_, target) in enumerate(plans):
            os.replace(staged[index], target)
            replaced.append(index)
    except BaseException as exc:
        rollback_errors: list[str] = []
        for index in reversed(replaced):
            rec = records[index]
            target = plans[index][1]
            try:
                if rec["existed"]:
                    shutil.copy2(run_dir / rec["backup_relpath"], target)
                elif target.exists():
                    target.unlink()
            except OSError as rollback_exc:
                rollback_errors.append(f"{rec['relpath']}: {rollback_exc}")
        for path in staged:
            try:
                if path.exists():
                    path.unlink()
            except OSError:
                pass
        manifest["status"] = "rolled_back" if not rollback_errors else "rollback_incomplete"
        manifest["error"] = f"{type(exc).__name__}: {exc}"
        manifest["rollback_errors"] = rollback_errors
        try:
            _write_json_file(run_dir / "backup_manifest.json", manifest)
        except OSError:
            pass
        if rollback_errors:
            raise BridgeError(
                f"--apply failed ({type(exc).__name__}: {exc}) and rollback was incomplete "
                f"({'; '.join(rollback_errors)}); backup run: {run_dir}"
            ) from exc
        raise BridgeError(
            f"--apply failed ({type(exc).__name__}: {exc}); all replaced targets were rolled "
            f"back. Backup run kept for inspection: {run_dir}"
        ) from exc

    manifest["status"] = "applied"
    manifest["applied_utc"] = datetime.now(timezone.utc).isoformat(timespec="seconds")
    _write_json_file(run_dir / "backup_manifest.json", manifest)
    print(
        f"Backed up {manifest['n_existing']} existing canonical file(s) to: {run_dir}"
    )
    return run_dir


def _manifest_status(run_dir: Path) -> str:
    try:
        data = json.loads((run_dir / "backup_manifest.json").read_text(encoding="utf-8"))
        return str(data.get("status", ""))
    except (OSError, json.JSONDecodeError):
        return ""


def _resolve_restore_run(requested: str, backup_root: Path) -> Path:
    requested = (requested or "").strip()
    if requested and requested != "__latest__":
        path = Path(requested).expanduser().resolve()
        if (path / "backup_manifest.json").is_file():
            return path
        runs = (
            [p for p in path.iterdir() if p.is_dir() and (p / "backup_manifest.json").is_file()]
            if path.is_dir()
            else []
        )
        if runs:
            return sorted(runs, key=lambda p: p.name)[-1]
        raise BridgeError(
            f"--restore run directory not found or has no backup_manifest.json: {path}"
        )
    if (backup_root / "backup_manifest.json").is_file():
        return backup_root
    candidates = (
        [
            p
            for p in sorted(backup_root.iterdir(), key=lambda x: x.name)
            if p.is_dir()
            and (p / "backup_manifest.json").is_file()
            and _manifest_status(p) in ("applied", "applying", "rollback_incomplete")
        ]
        if backup_root.is_dir()
        else []
    )
    if not candidates:
        raise BridgeError(
            f"no unrestored --apply backup run found under: {backup_root} "
            "(pass a run directory explicitly to --restore to repeat a restore)"
        )
    return candidates[-1]


def _restore_outputs(template_root: Path, run_dir: Path) -> None:
    """Restore canonical targets from an ``--apply`` backup run."""
    manifest_path = run_dir / "backup_manifest.json"
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise BridgeError(f"could not read backup manifest {manifest_path}: {exc}") from exc
    files = manifest.get("files")
    if not isinstance(files, list) or not files:
        raise BridgeError(f"backup manifest has no file records: {manifest_path}")

    dest_root = template_root.resolve()
    entries: list[tuple[dict[str, Any], Path, Path | None]] = []
    for rec in files:
        rel = _safe_relpath(str(rec.get("relpath", "")))
        target = dest_root / rel
        if not target.parent.is_dir():
            raise BridgeError(f"restore destination directory does not exist: {target.parent}")
        if target.exists() and not target.is_file():
            raise BridgeError(f"restore target exists but is not a regular file: {target}")
        src: Path | None = None
        if rec.get("existed"):
            backup_rel = str(rec.get("backup_relpath") or "")
            if not backup_rel:
                raise BridgeError(
                    f"backup manifest entry has no backup_relpath: {rec.get('relpath')}"
                )
            src = run_dir / _safe_relpath(backup_rel)
            if not src.is_file():
                raise BridgeError(f"backup file missing: {src}")
            expected = str(rec.get("sha256_before") or "")
            if expected and _sha256_file(src) != expected:
                raise BridgeError(f"backup file checksum mismatch: {src}")
        entries.append((rec, target, src))

    changed_since_apply: list[str] = []
    restore_plan: list[tuple[Path, Path]] = []
    created_targets: list[tuple[dict[str, Any], Path]] = []
    pid = os.getpid()
    for index, (rec, target, src) in enumerate(entries):
        if rec.get("existed") and src is not None:
            after_hash = str(rec.get("sha256_after") or "")
            if after_hash and target.is_file() and _sha256_file(target) != after_hash:
                changed_since_apply.append(str(rec.get("relpath")))
            tmp = target.with_name(f".{target.name}.bridge_restore_{pid}_{index}.tmp")
            try:
                shutil.copy2(src, tmp)
            except OSError as exc:
                for staged_tmp, _ in restore_plan + [(tmp, target)]:
                    try:
                        if staged_tmp.exists():
                            staged_tmp.unlink()
                    except OSError:
                        pass
                raise BridgeError(f"restore staging failed for {target}: {exc}") from exc
            restore_plan.append((tmp, target))
        else:
            created_targets.append((rec, target))

    restored = 0
    removed = 0
    try:
        for tmp, target in restore_plan:
            os.replace(tmp, target)
            restored += 1
        for _, target in created_targets:
            if target.exists():
                target.unlink()
                removed += 1
    except OSError as exc:
        for tmp, _ in restore_plan:
            try:
                if tmp.exists():
                    tmp.unlink()
            except OSError:
                pass
        raise BridgeError(
            f"restore failed midway ({exc}); run --restore again to finish restoring from {run_dir}"
        ) from exc

    record = {
        "restored_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "run_id": manifest.get("run_id", run_dir.name),
        "template_root": str(dest_root),
        "n_restored": restored,
        "n_removed_created_by_apply": removed,
        "targets_changed_since_apply": changed_since_apply,
    }
    try:
        with (run_dir / "restore_history.jsonl").open("a", encoding="utf-8") as fh:
            fh.write(json.dumps(record, ensure_ascii=False) + "\n")
    except OSError:
        pass
    # Mark the run as restored so a bare `--restore` walks back through earlier
    # apply runs one at a time (newest first) instead of restoring this one again.
    manifest["status"] = "restored"
    manifest["restored_utc"] = record["restored_utc"]
    try:
        _write_json_file(manifest_path, manifest)
    except OSError:
        pass
    print(f"Restored {restored} canonical file(s) from backup run: {run_dir}")
    if removed:
        print(f"Removed {removed} file(s) that this apply run had created.")
    if changed_since_apply:
        print(
            f"Note: {len(changed_since_apply)} target(s) differed from the post-apply checksum "
            "before restore (restored from backup anyway): "
            + ", ".join(changed_since_apply[:5])
        )


# ---------------------------------------------------------------------------
# Verification
# ---------------------------------------------------------------------------
def _sorted_waves_equal(a: Any, b: Any) -> bool:
    if len(a) != len(b):
        return False
    return all(
        np.array_equal(np.sort(np.asarray(x).ravel().astype(int)), np.sort(np.asarray(y).ravel().astype(int)))
        for x, y in zip(a, b)
    )


def _array_equal_safe(a: Any, b: Any) -> bool:
    try:
        return bool(np.array_equal(np.asarray(a), np.asarray(b)))
    except Exception:
        return False


def _verify(
    outputs: list[PlannedOutput],
    template_root: Path,
    selected: list[dict[str, str]],
) -> tuple[bool, list[str]]:
    lines: list[str] = []
    failures: list[str] = []
    fig2d_items = [o for o in outputs if o.kind == "fig2d"]
    fig4_items = [o for o in outputs if o.kind == "fig4"]
    s7_rlt = {(o.islet, o.relpath.name): o for o in outputs if o.kind == "s7_rlt"}
    s7_ori = {(o.islet, o.relpath.name): o for o in outputs if o.kind == "s7_ori"}
    s7_islets = sorted({o.islet for o in outputs if o.cohort == "ablation"})

    # ---- Figure 2D ----
    f2_checked = f2_matched = 0
    f2_rows_checked = f2_rows_matched = 0
    f2_meta_matched = 0
    for item in fig2d_items:
        canonical_path = template_root / item.relpath
        if not canonical_path.is_file():
            # only_3D baseline members have no canonical Figure 2D file by design.
            sel = next((r for r in selected if r["cohort"] == item.cohort and r["islet"] == item.islet), None)
            if sel is not None and sel["if22"] != "1":
                lines.append(f"  Fig2D {item.cohort}/{item.islet}: no canonical Figure 2D reference (optional all-40 extension)")
                continue
            failures.append(f"Fig2D {item.cohort}/{item.islet}: canonical reference missing: {canonical_path}")
            continue
        f2_checked += 1
        tvar = _load_expression(canonical_path)
        if tvar is None:
            failures.append(f"Fig2D {item.cohort}/{item.islet}: canonical reference is empty: {canonical_path}")
            continue
        canonical_records = decode_canonical_fig2d(tvar, f"canonical Fig2D {item.cohort}/{item.islet}")
        payload = item.payload["Expression1"]
        planned_origins = [
            origin_union_1based(_record_origin_clusters(fields))
            for fields in _iter_record_fields(payload)
        ]
        planned_fields = list(_iter_record_fields(payload))
        nrows_ok = len(planned_origins) == len(canonical_records)
        row_ok = nrows_ok and all(
            a == t.origin_union for a, t in zip(planned_origins, canonical_records)
        )
        f2_rows_checked += max(len(planned_origins), len(canonical_records))
        f2_rows_matched += sum(1 for a, t in zip(planned_origins, canonical_records) if a == t.origin_union)
        if row_ok:
            f2_matched += 1
        else:
            for i, (a, t) in enumerate(zip(planned_origins, canonical_records), start=1):
                if a != t.origin_union:
                    failures.append(
                        f"Fig2D {item.cohort}/{item.islet} row {i}: origin mismatch "
                        f"({len(a)} vs {len(t.origin_union)} cells; planned={a[:8]} canonical={t.origin_union[:8]})"
                    )
                    break
            if not nrows_ok:
                failures.append(
                    f"Fig2D {item.cohort}/{item.islet}: row count {len(planned_origins)} != canonical {len(canonical_records)}"
                )
        # Metadata check: path and third must equal the canonical template when
        # template metadata was used; otherwise compare raw fallback where possible.
        meta_ok = False
        if nrows_ok:
            meta_ok = True
            for idx, (fields, t) in enumerate(zip(planned_fields, canonical_records), start=1):
                p_planned = np.asarray(fields[1], dtype=float)
                p_canon = np.asarray(t.path, dtype=float)
                third_planned = np.asarray(fields[2], dtype=float) if len(fields) >= 3 else np.zeros((0, 0))
                third_canon = np.asarray(t.third, dtype=float) if t.third is not None else np.zeros((0, 0))
                if not _array_equal_safe(p_planned, p_canon) or not _array_equal_safe(third_planned, third_canon):
                    meta_ok = False
                    break
        if meta_ok:
            f2_meta_matched += 1
        elif f2_checked:
            failures.append(
                f"Fig2D {item.cohort}/{item.islet}: meanpath/third metadata differs from canonical template "
                f"(metadata_source={item.summary.get('metadata_source')})"
            )
    if f2_checked:
        lines.append(
            f"  Fig2D: {f2_matched}/{f2_checked} islets match "
            f"(rows {f2_rows_matched}/{f2_rows_checked}; meanpath+third exact {f2_meta_matched}/{f2_checked})"
        )

    # ---- Figure 4 ----
    f4_checked = f4_matched = 0
    f4_meta_matched = 0
    f4_w10_checked = f4_w10_matched = 0
    f4_wd_checked = f4_wd_matched = 0
    for item in fig4_items:
        canonical_path = template_root / item.relpath
        if not canonical_path.is_file():
            failures.append(f"Fig4 {item.cohort}/{item.islet}: canonical reference missing: {canonical_path}")
            continue
        f4_checked += 1
        with np.load(canonical_path, allow_pickle=True) as z:
            canon = {k: z[k] for k in z.files}
        planned = item.payload
        w10_ok = _sorted_waves_equal(planned["waves_10G"], canon.get("waves_10G", []))
        wd_ok = _sorted_waves_equal(planned["waves_drug"], canon.get("waves_drug", []))
        nonwave_keys = sorted((set(planned) | set(canon)) - {"waves_10G", "waves_drug"})
        meta_ok = set(planned) == set(canon) and all(
            _array_equal_safe(planned.get(k), canon.get(k)) for k in nonwave_keys
        )
        f4_w10_checked += len(canon.get("waves_10G", []))
        f4_w10_matched += sum(
            1
            for a, b in zip(planned["waves_10G"], canon.get("waves_10G", []))
            if np.array_equal(np.sort(np.asarray(a).ravel().astype(int)), np.sort(np.asarray(b).ravel().astype(int)))
        )
        f4_wd_checked += len(canon.get("waves_drug", []))
        f4_wd_matched += sum(
            1
            for a, b in zip(planned["waves_drug"], canon.get("waves_drug", []))
            if np.array_equal(np.sort(np.asarray(a).ravel().astype(int)), np.sort(np.asarray(b).ravel().astype(int)))
        )
        if w10_ok and wd_ok:
            f4_matched += 1
        else:
            if not w10_ok:
                failures.append(
                    f"Fig4 {item.cohort}/{item.islet}: waves_10G mismatch "
                    f"({len(planned['waves_10G'])} vs {len(canon.get('waves_10G', []))} waves)"
                )
            if not wd_ok:
                failures.append(
                    f"Fig4 {item.cohort}/{item.islet}: waves_drug mismatch "
                    f"({len(planned['waves_drug'])} vs {len(canon.get('waves_drug', []))} waves)"
                )
        if meta_ok:
            f4_meta_matched += 1
        else:
            failures.append(f"Fig4 {item.cohort}/{item.islet}: non-wave template arrays not preserved")
    if f4_checked:
        lines.append(
            f"  Fig4:  {f4_matched}/{f4_checked} islets match "
            f"(waves_10G {f4_w10_matched}/{f4_w10_checked}, waves_drug {f4_wd_matched}/{f4_wd_checked}; "
            f"non-wave template arrays exact {f4_meta_matched}/{f4_checked})"
        )

    # ---- S7 ablation ----
    s7_islet_matched = 0
    s7_phase_checked = s7_phase_matched = 0
    s7_rows_checked = s7_rows_matched = 0
    s7_ori_checked = s7_ori_matched = 0
    s7_path_checked = s7_path_matched = 0
    for islet in s7_islets:
        islet_ok = True
        for phase, rlt_name, ori_name, _, _ in ABLATION_PHASES:
            rel_rlt = S7_REL / islet / rlt_name
            rel_ori = S7_REL / islet / ori_name
            item_rlt = s7_rlt.get((islet, rlt_name))
            item_ori = s7_ori.get((islet, ori_name))
            if item_rlt is None or item_ori is None:
                failures.append(f"S7 {islet}/{phase}: missing planned output")
                islet_ok = False
                continue
            canonical_rlt_path = template_root / rel_rlt
            canonical_ori_path = template_root / rel_ori
            if not canonical_rlt_path.is_file() or not canonical_ori_path.is_file():
                failures.append(f"S7 {islet}/{phase}: canonical reference missing")
                islet_ok = False
                continue
            s7_phase_checked += 1
            tvar = _load_expression(canonical_rlt_path)
            if tvar is None:
                failures.append(f"S7 {islet}/{phase}: canonical rlt empty")
                islet_ok = False
                continue
            canonical_records = decode_canonical_rlt(tvar, f"canonical S7 {islet}/{phase}")
            payload_records = list(_iter_record_fields(item_rlt.payload["Expression1"]))
            planned_origins = [origin_union_1based(_record_origin_clusters(f)) for f in payload_records]
            canon_origins = [r.origin_union for r in canonical_records]
            n_ok = len(planned_origins) == len(canon_origins)
            s7_rows_checked += max(len(planned_origins), len(canon_origins))
            s7_rows_matched += sum(1 for a, b in zip(planned_origins, canon_origins) if a == b)
            origins_ok = n_ok and all(a == b for a, b in zip(planned_origins, canon_origins))
            if not origins_ok:
                for i, (a, b) in enumerate(zip(planned_origins, canon_origins), start=1):
                    if a != b:
                        failures.append(
                            f"S7 {islet}/{phase} row {i}: origin mismatch ({len(a)} vs {len(b)} cells)"
                        )
                        break
                if not n_ok:
                    failures.append(
                        f"S7 {islet}/{phase}: row count {len(planned_origins)} != canonical {len(canon_origins)}"
                    )
                islet_ok = False

            # Paths: bridge preserves raw paths (cleared for slow rows); canonical
            # S7 stores the same paths.
            path_ok = n_ok
            if n_ok:
                for fields, crec in zip(payload_records, canonical_records):
                    p_planned = np.asarray(fields[1], dtype=float)
                    p_canon = np.asarray(crec.path, dtype=float)
                    s7_path_checked += 1
                    if not _array_equal_safe(p_planned, p_canon):
                        path_ok = False
                        break
                    s7_path_matched += 1
            if not path_ok:
                failures.append(f"S7 {islet}/{phase}: mean-path arrays differ from canonical S7")
                islet_ok = False

            # all_ori exact table match.
            t_ori = _load_expression(canonical_ori_path)
            if t_ori is None:
                failures.append(f"S7 {islet}/{phase}: canonical all_ori empty")
                islet_ok = False
                continue
            s7_ori_checked += 1
            planned_table = np.asarray(item_ori.payload["Expression1"])
            if _array_equal_safe(planned_table, np.asarray(t_ori)):
                s7_ori_matched += 1
            else:
                failures.append(
                    f"S7 {islet}/{phase}: all_ori table differs "
                    f"(shape {planned_table.shape} vs {np.asarray(t_ori).shape}, "
                    f"values_equal={np.array_equal(planned_table, np.asarray(t_ori))})"
                )
                islet_ok = False

            if origins_ok and path_ok and _array_equal_safe(planned_table, np.asarray(t_ori)):
                s7_phase_matched += 1
        if islet_ok:
            s7_islet_matched += 1
    if s7_islets:
        lines.append(
            f"  S7:    {s7_islet_matched}/{len(s7_islets)} islets match; "
            f"{s7_phase_matched}/{s7_phase_checked} phase files match "
            f"(rows {s7_rows_matched}/{s7_rows_checked}; paths {s7_path_matched}/{s7_path_checked}; "
            f"all_ori exact {s7_ori_matched}/{s7_ori_checked})"
        )

    # Show verification gaps for selected islets that have no Figure 4 output by design.
    for row in selected:
        if row["cohort"] in ("GCG", "CYN") and row["fig4_primary"] == "0":
            lines.append(
                f"  Fig4:  {row['cohort']}/{row['islet']} not in the drug cohort; no Figure 4 npz expected"
            )

    lines.append(f"  RESULT: {'PASS' if not failures else 'FAIL'}")
    if failures:
        lines.append(f"  Failures ({len(failures)}):")
        lines.extend(f"    - {failure}" for failure in failures)
    return (not failures), lines


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        description="Bridge automatic raw WIs to slow-free Figure 2D / Figure 4 / S7 inputs.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__.split("Layouts", 1)[-1] if "Layouts" in __doc__ else None,
    )
    ap.add_argument("--raw-root", default=None, help="Package-layout raw WI root (default: <package>/rerun_WIs; with --smoke, rerun_WIs_smoke when present).")
    ap.add_argument("--gcg-root", default=None, help="Explicit GCG raw WI root (<islet>/10G_1_round_rlt.mat ...).")
    ap.add_argument("--cyn-root", default=None, help="Explicit CYN raw WI root.")
    ap.add_argument("--ablation-root", default=None, help="Explicit ablation raw WI root.")
    ap.add_argument("--ablation-slow-root", default=None, help="Directory containing <islet>/segfeature/slowse*.mat for ablation.")
    ap.add_argument("--ablation-slow-source", choices=("auto", "segfeature", "shape"), default="auto", help="Ablation slow-row source (default: auto = segfeature with shape fallback).")
    ap.add_argument("--manifest", default=str(HERE / "islet_manifest.csv"), help="Islet manifest CSV (default: raw_to_WI/islet_manifest.csv).")
    ap.add_argument("--out-root", default=str(PACKAGE_ROOT / "rerun_downstream"), help="Bridge output tree (default: <package>/rerun_downstream).")
    ap.add_argument("--template-root", default=str(PACKAGE_ROOT), help="Canonical downstream tree used for metadata templates and --apply destination (default: package root).")
    ap.add_argument("--apply", action="store_true", help="Copy bridged outputs into the canonical downstream locations under --template-root (off by default). Each apply creates a fresh timestamped backup run and rolls back on failure.")
    ap.add_argument("--backup-dir", default=None, help="Backup root for --apply runs; each apply gets a fresh run_<UTC-timestamp>/ subdirectory (default: <template-root>/rerun_downstream_apply_backup).")
    ap.add_argument("--restore", nargs="?", const="__latest__", default=None, metavar="RUN_DIR", help="Restore canonical files from an --apply backup run and exit. Omit RUN_DIR to use the most recent run under --backup-dir; or pass a run_* directory.")
    ap.add_argument("--verify", "--check", dest="verify", action="store_true", help="Build in memory and compare with canonical downstream WIs; writes nothing.")
    ap.add_argument("--dry-run", action="store_true", help="Build and report in memory; writes nothing.")
    ap.add_argument("--strict", action="store_true", help="Fail on Figure 2D metadata fallback or ablation slow-segmentation mismatches.")
    ap.add_argument("--smoke", action="store_true", help="Restrict to GCG/Islet_1_1, CYN/Islet_4_2 and ablation/Islet_1_1.")
    ap.add_argument("--cohort", choices=("all", "GCG", "CYN", "ablation"), default="all", help="Restrict to one cohort.")
    ap.add_argument("--islet", default=None, help="Comma-separated islet selectors (Islet_x or COHORT:Islet_x).")
    ap.add_argument("--fig2d-all-baseline", action="store_true", help="Also write Figure 2D for the 40-islet baseline (default: 22-IF only).")
    ap.add_argument("--quiet", action="store_true", help="Suppress per-islet build lines.")
    return ap


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    if args.restore is not None:
        for flag, flag_name in (
            (args.apply, "--apply"),
            (args.verify, "--verify"),
            (args.dry_run, "--dry-run"),
        ):
            if flag:
                raise BridgeError(f"{flag_name} cannot be combined with --restore")
        restore_root = Path(args.template_root).expanduser().resolve()
        if not restore_root.is_dir():
            raise BridgeError(f"--template-root is not a directory: {restore_root}")
        backup_root = _resolve_backup_root(restore_root, args.backup_dir)
        run_dir = _resolve_restore_run(args.restore, backup_root)
        _restore_outputs(restore_root, run_dir)
        return 0

    if args.verify and args.apply:
        raise BridgeError("--verify cannot be combined with --apply")
    if args.dry_run and args.apply:
        raise BridgeError("--dry-run cannot be combined with --apply")

    manifest = _read_manifest(Path(args.manifest).expanduser().resolve())
    selected = _select_islets(manifest, args.smoke, args.cohort, args.islet)
    raw_roots = _resolve_raw_roots(args)
    _require_raw_root(raw_roots, selected)
    template_root = Path(args.template_root).expanduser().resolve()
    if not template_root.is_dir():
        raise BridgeError(f"--template-root is not a directory: {template_root}")
    out_root = Path(args.out_root).expanduser().resolve()

    # Guard against writing the bridge tree into canonical downstream data.  With
    # --apply the canonical files are only changed by the backed-up/transactional
    # apply below, never by this initial bridge-tree write.
    canonical_dirs = [template_root / FIG2D_REL, template_root / FIG4_REL, template_root / S7_REL]
    if not args.verify and not args.dry_run:
        for canon in canonical_dirs:
            try:
                out_root.relative_to(canon.resolve())
            except ValueError:
                continue
            raise BridgeError(
                f"--out-root {out_root} is inside canonical downstream data {canon}; "
                "use a separate bridge directory (e.g. rerun_downstream) and --apply to update canonical files"
            )
        if out_root == template_root:
            raise BridgeError(
                "--out-root must not be the canonical --template-root itself; "
                "use a separate bridge directory (e.g. rerun_downstream)"
            )

    slow_root = _resolve_ablation_slow_root(args, raw_roots)
    outputs: list[PlannedOutput] = []
    summaries: list[dict[str, Any]] = []

    gc_outputs, gc_summaries = _build_gcg_cyn(args, selected, raw_roots, template_root)
    outputs.extend(gc_outputs)
    summaries.extend(gc_summaries)
    abl_outputs, abl_summaries = _build_ablation(args, selected, raw_roots, slow_root)
    outputs.extend(abl_outputs)
    summaries.extend(abl_summaries)

    if not outputs:
        raise BridgeError("no bridge outputs were planned; check cohort/islet selection and raw roots")

    if not args.quiet and not args.verify:
        for row in summaries:
            art = row["artifact"]
            if art == "fig2d":
                print(
                    f"[fig2d] {row['cohort']}/{row['islet']}: raw={row['rows_raw']} "
                    f"slow={row['removed_slow']} rows={row['rows_out']} metadata={row['metadata_source']}"
                )
            elif art == "fig4":
                print(
                    f"[fig4]  {row['cohort']}/{row['islet']}: waves_10G={row['waves_10G']} "
                    f"waves_drug={row['waves_drug']} slow={row['removed_slow']} "
                    f"empty={row['removed_empty']} metadata={row['metadata_source']}"
                )
            elif art == "fig4_skipped":
                print(f"[fig4]  {row['cohort']}/{row['islet']}: skipped ({row['note']})")
            elif art.startswith("s7_"):
                print(
                    f"[s7]    {row['islet']} {art[3:]}: rows={row['rows_raw']}->{row['rows_out']} "
                    f"slow_cleared={row['removed_slow']} waves={row['waves_10G'] or row['waves_drug']} "
                    f"source={row['metadata_source']}"
                )

    print(f"Raw roots: GCG={raw_roots['GCG']}; CYN={raw_roots['CYN']}; ablation={raw_roots['ablation']}")
    print(f"Template root: {template_root}")
    print(f"Selected islets: {len(selected)}; planned output files: {len(outputs)}")

    if args.verify:
        ok, lines = _verify(outputs, template_root, selected)
        print("\nVERIFY (no files written)")
        for line in lines:
            print(line)
        if not ok:
            print("Verification FAILED.", file=sys.stderr)
            return 1
        return 0

    if args.dry_run:
        print("DRY RUN: no files written.")
        return 0

    _write_outputs(out_root, outputs)
    summary_path = _write_summary_csv(out_root, summaries)
    print(f"Bridge tree written: {out_root} ({len(outputs)} files)")
    print(f"Summary CSV: {summary_path}")

    if args.apply:
        backup_root = _resolve_backup_root(template_root, args.backup_dir)
        run_dir = _apply_outputs(template_root, outputs, backup_root)
        print(f"Applied {len(outputs)} bridged WI files to canonical downstream locations under: {template_root}")
        print(f"Backup run: {run_dir}")
        print("To undo this apply: python raw_to_WI/build_downstream_wis.py --restore")
    else:
        print("Canonical downstream data were not modified (pass --apply to overwrite them).")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except BridgeError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(2)
