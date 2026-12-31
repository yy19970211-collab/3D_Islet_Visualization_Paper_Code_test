"""Reproduce the statistical tables and statistical panels for all figures.

Usage (from the package root):
    python run_all.py
    python run_all.py --only Figure_2
"""
from __future__ import annotations

import argparse
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FIGURES = ["Figure_1", "Figure_2", "Figure_3", "Figure_4"]


def run_step(label: str, script: Path, args: list[str] | None = None, cwd: Path | None = None) -> bool:
    print(f"\n=== {label} ===", flush=True)
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    t0 = time.time()
    proc = subprocess.run([sys.executable, "-B", str(script), *(args or [])], cwd=str(cwd or ROOT), env=env)
    print(f"=== {label}: exit {proc.returncode} ({time.time() - t0:.1f} s) ===", flush=True)
    return proc.returncode == 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0] if __doc__ else None)
    ap.add_argument("--only", action="append", choices=FIGURES + ["manual_labels"],
                    help="run only the selected section(s); may be repeated")
    ap.add_argument("--skip-wi-smoke", action="store_true",
                    help="skip the read-only verification of the bundled WI smoke outputs")
    args = ap.parse_args()

    selected = set(args.only) if args.only else set(FIGURES + ["manual_labels"])
    failed: list[str] = []
    t0 = time.time()

    if "manual_labels" in selected:
        checks = [
            ("Rebuild manual-label base tables",
             ROOT / "manual_labels" / "code" / "build_fig4_inputs.py", None),
            ("Rebuild Figure 4 manual summaries",
             ROOT / "manual_labels" / "code" / "build_fig4_manual_summaries.py", None),
            ("Check Figure 4 manual summaries",
             ROOT / "manual_labels" / "code" / "build_fig4_manual_summaries.py", ["--check"]),
        ]
        for label, script, extra in checks:
            if not run_step(label, script, extra):
                failed.append(label)
                break

    for fig in FIGURES:
        if fig not in selected:
            continue
        script = ROOT / fig / "run_all.py"
        if not script.is_file():
            print(f"ERROR: missing {script}", file=sys.stderr)
            failed.append(fig)
            continue
        if not run_step(fig, script):
            failed.append(fig)

    if not args.skip_wi_smoke:
        label = "WI smoke check"
        ok = run_step(label, ROOT / "raw_to_WI" / "compare_WIs.py", ["--smoke", "--expected-only"])
        if not ok:
            failed.append(label)

    print(f"\nTotal time: {time.time() - t0:.1f} s")
    if failed:
        print("FAILED: " + ", ".join(failed))
        return 1
    print("All selected sections completed successfully.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
