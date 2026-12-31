#!/usr/bin/env python3
"""Verify regenerated automatic WIs against canonical archived WIs (read-only).

Default comparison target (--mode main): the two main wave-origin files per islet
  * GCG / CYN : 10G_1_round_rlt.mat and 10G_glucagon_rlt.mat
  * ablation  : 10G_1_round_rlt.mat and 10G_abla_rlt.mat
for all 58 islets in islet_manifest.csv.

The canonical reference is the external Data_Manuscript tree:
  GCG      : 3D_All_Data_GCG/Fast_wave_WI
  CYN      : 3D_All_Data_CYN/Fast_wave_WI_CYN
  ablation : 3D_All_Data_Ablation/DTG_wave_origin_calculation
If the canonical tree is not available (or --expected-only is used), the script
falls back to the bundled expected SHA-256 table (expected_WI_sha256.csv, 116
main-WI hashes for the 58 islets). No file under the canonical tree is modified.

Examples (run from the package root):
  python raw_to_WI/compare_WIs.py
  python raw_to_WI/compare_WIs.py --smoke
  python raw_to_WI/compare_WIs.py --generated-dir rerun_WIs --canonical-root "..\\..\\Data_Manuscript"
  python raw_to_WI/compare_WIs.py --smoke --expected-only
  python raw_to_WI/compare_WIs.py --smoke --mode all

The byte-exact verification target is the main WI files (default --mode main).
--mode all additionally compares the regenerated summary exports; differences
there are reported as informational unless --strict is given.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import os
import sys
from collections import Counter, defaultdict
from pathlib import Path


CANONICAL_SUBDIR = {
    "GCG": "3D_All_Data_GCG/Fast_wave_WI",
    "CYN": "3D_All_Data_CYN/Fast_wave_WI_CYN",
    "ablation": "3D_All_Data_Ablation/DTG_wave_origin_calculation",
}
EXPECTED_COHORTS = {"GCG": 23, "CYN": 17, "ablation": 18}
EXPECTED_SUBCOHORTS = {
    "GCG_Finalized": 12,
    "GCG_only3D": 11,
    "CYN_IF": 10,
    "CYN_only3D": 7,
    "ablation": 18,
}
EXPECTED_FLAGS = {
    "baseline40": 40,
    "if22": 22,
    "drug_gcg": 23,
    "drug_cyn": 16,
    "ablation18": 18,
    "fig4_primary": 39,
}
SMOKE_ISLETS = {("GCG", "Islet_1_1"), ("CYN", "Islet_4_2"), ("ablation", "Islet_1_1")}
OK_STATUSES = {"same", "same_expected"}
FAIL_STATUSES = {"DIFF", "DIFF_expected", "generated_missing"}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_args() -> argparse.Namespace:
    here = Path(__file__).resolve().parent
    pkg_root = here.parent

    ap = argparse.ArgumentParser(
        description="Verify regenerated automatic WIs against canonical archived WIs.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    ap.add_argument(
        "--generated-dir",
        default=None,
        help="Directory containing <cohort>/<islet>/*.mat. Default: <package>/rerun_WIs "
        "(or <package>/rerun_WIs_smoke with --smoke).",
    )
    ap.add_argument(
        "--manifest",
        default=str(here / "islet_manifest.csv"),
        help="Islet manifest CSV (default: raw_to_WI/islet_manifest.csv).",
    )
    ap.add_argument(
        "--expected-hashes",
        default=str(here / "expected_WI_sha256.csv"),
        help="Bundled expected SHA-256 table (default: raw_to_WI/expected_WI_sha256.csv).",
    )
    ap.add_argument(
        "--canonical-root",
        default=None,
        help="Read-only root of Data_Manuscript. Default: WI_CANONICAL_ROOT, then "
        "DATA_MANUSCRIPT_ROOT, then <package>/../../Data_Manuscript.",
    )
    ap.add_argument(
        "--out-csv",
        default=None,
        help="Comparison CSV path. Default: <generated-dir>/WI_comparison.csv.",
    )
    ap.add_argument(
        "--mode",
        choices=("main", "all"),
        default="main",
        help="main = the two main WI files per islet (default, byte-exact target); "
        "all = every expected output file, including summary exports.",
    )
    ap.add_argument(
        "--strict",
        action="store_true",
        help="With --mode all, fail if any compared file differs, including summary exports.",
    )
    ap.add_argument("--smoke", action="store_true", help="Restrict to the three smoke islets.")
    ap.add_argument(
        "--cohort",
        choices=("all", "GCG", "CYN", "ablation"),
        default="all",
        help="Restrict comparison to one cohort.",
    )
    ap.add_argument("--islet", default=None, help="Comma-separated islet IDs to restrict.")
    ap.add_argument(
        "--present-only",
        action="store_true",
        help="Skip rows whose generated file does not exist (useful for partial runs).",
    )
    ap.add_argument(
        "--expected-only",
        action="store_true",
        help="Do not read canonical files; verify against the bundled expected SHA-256 table.",
    )
    ap.add_argument(
        "--no-fail-on-missing",
        action="store_true",
        help="Do not exit non-zero for generated files that are missing.",
    )
    args = ap.parse_args()
    args.pkg_root = pkg_root
    args.here = here

    if args.generated_dir is None:
        default_name = "rerun_WIs_smoke" if args.smoke else "rerun_WIs"
        args.generated_dir = str(pkg_root / default_name)
    args.generated_dir = str(Path(args.generated_dir).expanduser().resolve())
    args.manifest = str(Path(args.manifest).expanduser().resolve())
    args.expected_hashes = str(Path(args.expected_hashes).expanduser().resolve())
    if args.out_csv is None:
        args.out_csv = str(Path(args.generated_dir) / "WI_comparison.csv")
    args.out_csv = str(Path(args.out_csv).expanduser().resolve())

    if args.canonical_root is None:
        env_root = os.environ.get("WI_CANONICAL_ROOT") or os.environ.get("DATA_MANUSCRIPT_ROOT")
        if env_root:
            args.canonical_root = env_root
        else:
            args.canonical_root = str(pkg_root.parent.parent / "Data_Manuscript")
    args.canonical_root = str(Path(args.canonical_root).expanduser().resolve())
    return args


def read_manifest(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise SystemExit(f"Manifest not found: {path}")
    with path.open(newline="", encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
    if len(rows) != 58:
        raise SystemExit(f"Manifest integrity error: expected 58 islets, found {len(rows)}.")
    for key, expected in EXPECTED_COHORTS.items():
        n = sum(1 for r in rows if r["cohort"] == key)
        if n != expected:
            raise SystemExit(f"Manifest integrity error: cohort {key} has {n} rows, expected {expected}.")
    for key, expected in EXPECTED_SUBCOHORTS.items():
        n = sum(1 for r in rows if r["subcohort"] == key)
        if n != expected:
            raise SystemExit(f"Manifest integrity error: subcohort {key} has {n} rows, expected {expected}.")
    for key, expected in EXPECTED_FLAGS.items():
        n = sum(1 for r in rows if r[key] == "1")
        if n != expected:
            raise SystemExit(f"Manifest integrity error: flag {key} has {n} rows set to 1, expected {expected}.")
    m42 = [r for r in rows if r["cohort"] == "CYN" and r["islet"] == "Islet_4_2"]
    if len(m42) != 1:
        raise SystemExit("Manifest integrity error: CYN Islet_4_2 row missing or duplicated.")
    r42 = m42[0]
    if not (r42["baseline40"] == "1" and r42["if22"] == "1" and r42["drug_cyn"] == "0" and r42["fig4_primary"] == "0"):
        raise SystemExit("Manifest integrity error: CYN Islet_4_2 flags are inconsistent.")
    return rows


def read_expected_hashes(path: Path) -> dict[tuple[str, str, str], dict[str, str]]:
    if not path.is_file():
        print(f"WARNING: expected hash table not found: {path}", file=sys.stderr)
        return {}
    with path.open(newline="", encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
    table = {(r["cohort"], r["islet"], r["file"]): r for r in rows}
    if len(table) != 116:
        print(
            f"WARNING: expected hash table has {len(table)} rows; expected 116 main-WI hashes for 58 islets.",
            file=sys.stderr,
        )
    return table


def select_islets(rows: list[dict[str, str]], args: argparse.Namespace) -> list[dict[str, str]]:
    selected = rows
    if args.smoke:
        selected = [r for r in selected if (r["cohort"], r["islet"]) in SMOKE_ISLETS]
    if args.cohort != "all":
        selected = [r for r in selected if r["cohort"] == args.cohort]
    if args.islet:
        wanted = {x.strip() for x in args.islet.split(",") if x.strip()}
        selected = [r for r in selected if r["islet"] in wanted]
    return selected


def main() -> int:
    args = parse_args()
    manifest_path = Path(args.manifest)
    expected_path = Path(args.expected_hashes)
    generated_root = Path(args.generated_dir)
    canonical_root = Path(args.canonical_root)
    out_csv = Path(args.out_csv)

    manifest_rows = read_manifest(manifest_path)
    expected_hashes = read_expected_hashes(expected_path)
    selected = select_islets(manifest_rows, args)
    if not selected:
        print("ERROR: no islets matched the selection.", file=sys.stderr)
        return 2

    canonical_available = canonical_root.is_dir() and not args.expected_only
    if not args.expected_only and not canonical_root.is_dir():
        print(
            f"WARNING: canonical root not found: {canonical_root}. "
            "Falling back to bundled expected SHA-256 hashes where available.",
            file=sys.stderr,
        )

    rows_out: list[dict[str, object]] = []
    for mel in selected:
        cohort = mel["cohort"]
        islet = mel["islet"]
        subcohort = mel["subcohort"]
        manual_name = mel["manual_figure_name"]
        main_files = [mel["main_WI_10G_file"], mel["main_WI_second_file"]]
        if args.mode == "main":
            files = main_files
        else:
            files = [x for x in mel["expected_output_files"].split(";") if x]
        for fname in files:
            is_main = 1 if fname in main_files else 0
            gen_rel = f"{cohort}/{islet}/{fname}"
            gen_path = generated_root / cohort / islet / fname
            can_rel = f"{CANONICAL_SUBDIR[cohort]}/{islet}/{fname}"
            can_path = canonical_root / can_rel
            exp_row = expected_hashes.get((cohort, islet, fname))
            exp_sha = exp_row["expected_sha256"] if exp_row else ""
            exp_size = int(exp_row["expected_size"]) if exp_row else None

            gen_exists = gen_path.is_file()
            if not gen_exists and args.present_only:
                continue
            gen_sha = sha256_file(gen_path) if gen_exists else ""
            gen_size = gen_path.stat().st_size if gen_exists else None
            can_exists = canonical_available and can_path.is_file()
            can_sha = sha256_file(can_path) if can_exists else ""
            can_size = can_path.stat().st_size if can_exists else None

            reference = "none"
            note = ""
            if not gen_exists:
                status = "generated_missing"
                note = "generated .mat file not found"
            elif can_exists:
                reference = "canonical"
                if gen_sha == can_sha and (not exp_sha or gen_sha == exp_sha):
                    status = "same"
                    if exp_sha and gen_sha != exp_sha:
                        note = "generated matches canonical but differs from bundled expected hash"
                else:
                    status = "DIFF"
                    if exp_sha and can_sha != exp_sha:
                        note = "canonical file differs from bundled expected hash"
            elif exp_sha:
                reference = "expected"
                status = "same_expected" if gen_sha == exp_sha else "DIFF_expected"
                note = "canonical file unavailable; verified against bundled expected SHA-256"
            else:
                status = "no_reference"
                note = "no canonical file and no bundled expected hash"
            if not is_main and status == "DIFF" and not note:
                note = "secondary summary export; not part of byte-exact main-WI verification"

            rows_out.append(
                {
                    "cohort": cohort,
                    "subcohort": subcohort,
                    "islet": islet,
                    "manual_figure_name": manual_name,
                    "file": fname,
                    "is_main_WI": is_main,
                    "status": status,
                    "generated_sha256": gen_sha,
                    "canonical_sha256": can_sha,
                    "expected_sha256": exp_sha,
                    "generated_size": gen_size if gen_size is not None else "",
                    "canonical_size": can_size if can_size is not None else "",
                    "expected_size": exp_size if exp_size is not None else "",
                    "generated_relpath": gen_rel,
                    "canonical_relpath": can_rel,
                    "verification_reference": reference,
                    "note": note,
                }
            )

    if not rows_out:
        print("ERROR: no generated files were found to compare.", file=sys.stderr)
        return 2

    out_csv.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "cohort",
        "subcohort",
        "islet",
        "manual_figure_name",
        "file",
        "is_main_WI",
        "status",
        "generated_sha256",
        "canonical_sha256",
        "expected_sha256",
        "generated_size",
        "canonical_size",
        "expected_size",
        "generated_relpath",
        "canonical_relpath",
        "verification_reference",
        "note",
    ]
    with out_csv.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows_out)

    status_counts = Counter(r["status"] for r in rows_out)
    selected_names = {r["islet"] for r in selected}
    main_rows = [r for r in rows_out if r["is_main_WI"] == 1]
    main_status_counts = Counter(r["status"] for r in main_rows)

    print(f"Generated dir : {generated_root}")
    print(f"Manifest      : {manifest_path} ({len(manifest_rows)} islets)")
    print(f"Selected      : {len(selected)} islet(s); mode={args.mode}; files compared={len(rows_out)}")
    if args.expected_only:
        print("Reference     : bundled expected SHA-256 (--expected-only; canonical files not read)")
    elif args.mode == "main":
        print(
            "Reference     : "
            + (f"canonical WIs ({canonical_root}) + bundled expected SHA-256" if canonical_available else f"bundled expected SHA-256 (canonical root unavailable: {canonical_root})")
        )
    else:
        print(
            "Reference     : "
            + (f"canonical WIs ({canonical_root}); main WIs also checked against bundled expected SHA-256" if canonical_available else f"bundled expected SHA-256 for main WIs only (canonical root unavailable: {canonical_root})")
        )
    print(f"Expected table: {expected_path} ({len(expected_hashes)} main-WI hashes)")
    print(
        "Main WI files : "
        + ", ".join(f"{k}={v}" for k, v in sorted(main_status_counts.items()))
        + f"  (total {len(main_rows)})"
    )
    if args.mode == "all":
        print("All files     : " + ", ".join(f"{k}={v}" for k, v in sorted(status_counts.items())))
    by_cohort = defaultdict(Counter)
    for r in rows_out:
        by_cohort[r["cohort"]][r["status"]] += 1
    for cohort in ("GCG", "CYN", "ablation"):
        if cohort in by_cohort:
            print(f"  {cohort:8s}: " + ", ".join(f"{k}={v}" for k, v in sorted(by_cohort[cohort].items())))
    if args.mode == "all":
        print("Note: byte-exact verification target is the main WI files (mode=main); summary exports are regenerated notebook outputs.")

    # Validate that every selected islet's main WIs have an expected hash row.
    missing_expected = []
    for mel in selected:
        for fname in (mel["main_WI_10G_file"], mel["main_WI_second_file"]):
            if (mel["cohort"], mel["islet"], fname) not in expected_hashes:
                missing_expected.append(f"{mel['cohort']}/{mel['islet']}/{fname}")
    if missing_expected:
        print(f"WARNING: {len(missing_expected)} selected main-WI file(s) lack a bundled expected hash.", file=sys.stderr)

    main_failures = [
        r for r in rows_out
        if r["status"] in ("DIFF", "DIFF_expected") and (r["is_main_WI"] == 1 or args.strict)
    ]
    secondary_diffs = [
        r for r in rows_out
        if r["status"] == "DIFF" and r["is_main_WI"] == 0 and not args.strict
    ]
    failures = list(main_failures)
    failures.extend(r for r in rows_out if r["status"] == "generated_missing")
    if args.no_fail_on_missing:
        failures = [r for r in failures if r["status"] != "generated_missing"]
    # A selected main WI with no reference at all is a verification failure.
    no_ref_main = [r for r in rows_out if r["status"] == "no_reference" and r["is_main_WI"] == 1]
    failures.extend(no_ref_main)

    print(f"Comparison CSV: {out_csv}")
    if args.mode == "all":
        print(
            f"Secondary summary files: {len(secondary_diffs)} differ"
            + (" (informational; use --strict to treat as failure)" if secondary_diffs and not args.strict else "")
        )
    if failures:
        print(f"FAILED: {len(failures)} row(s) did not verify.", file=sys.stderr)
        for r in failures[:20]:
            print(
                f"  {r['cohort']}/{r['islet']}/{r['file']}: {r['status']} "
                f"(generated={r['generated_sha256'][:16] or '-'}, canonical={r['canonical_sha256'][:16] or '-'}, expected={r['expected_sha256'][:16] or '-'})",
                file=sys.stderr,
            )
        if len(failures) > 20:
            print(f"  ... {len(failures) - 20} more in {out_csv}", file=sys.stderr)
        return 1
    msg = f"PASS: {len(main_rows)} main WI file(s) verified"
    if args.mode == "all":
        msg += f"; {len(rows_out)} file(s) total"
        if secondary_diffs and not args.strict:
            msg += f"; {len(secondary_diffs)} secondary summary file(s) differ (informational)"
    print(msg + ".")
    return 0


if __name__ == "__main__":
    sys.exit(main())
