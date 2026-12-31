"""Reproduce the Figure S6B statistical tables and panel.

Runs:
  1. build the S6B trace/summary tables from the two raw ROI tables;
  2. render the FigS6B panel;
  3. build the FigS6B plotting workbook.

Usage (from anywhere):
    python Figure_3/Sfigure_6/run_all.py
"""
from __future__ import annotations

import os
import subprocess
import sys
import time
from pathlib import Path

S6 = Path(__file__).resolve().parent
FIG_ROOT = S6.parent
PYTHON = sys.executable


def run_step(label: str, script: Path, args: list[str] | None = None) -> bool:
    print(f"\n=== {label} ===", flush=True)
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    t0 = time.time()
    proc = subprocess.run([PYTHON, "-B", str(script), *(args or [])], cwd=str(S6), env=env)
    print(f"=== {label}: exit {proc.returncode} ({time.time() - t0:.1f} s) ===", flush=True)
    return proc.returncode == 0


def main() -> int:
    steps = [
        ("S6B trace tables", S6 / "code" / "S6_build_trace_tables.py", None),
        ("S6B panel render", S6 / "code" / "render_figs6_panels.py", None),
        ("S6B plotting workbook", FIG_ROOT / "code" / "build_plot_data_workbooks.py",
         ["--panels", "FigS6B"]),
    ]
    failed: list[str] = []
    t0 = time.time()
    for label, script, args in steps:
        if not script.is_file():
            print(f"ERROR: missing {script}", file=sys.stderr)
            failed.append(label)
            break
        if not run_step(label, script, args):
            failed.append(label)
            break
    print(f"\nTotal time: {time.time() - t0:.1f} s")
    if failed:
        print("FAILED: " + ", ".join(failed), file=sys.stderr)
        return 1
    print("Figure S6: tables and panel completed successfully.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
