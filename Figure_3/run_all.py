"""Reproduce the Figure 3 statistical tables and panels (3B, 3C, 3D, S6B, S7A, S7B).

Runs, in order:
  1. rebuild/check the islet-level source table from the shared manual labels;
  2. build the Figure 3B/3C/3D result tables;
  3. run Sfigure_6 (S6B tables + panel + workbook);
  4. run Sfigure_7 (S7 K-score QC, tables, S7A/S7B panels + workbooks);
  5. render Fig3B/Fig3C/Fig3D and build their plotting workbooks.

Usage (from anywhere):
    python Figure_3/run_all.py
"""
from __future__ import annotations

import os
import subprocess
import sys
import time
from pathlib import Path

FIG_ROOT = Path(__file__).resolve().parent
PYTHON = sys.executable


def run_step(label: str, script: Path, args: list[str] | None = None, cwd: Path | None = None) -> bool:
    print(f"\n=== {label} ===", flush=True)
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    t0 = time.time()
    proc = subprocess.run(
        [PYTHON, "-B", str(script), *(args or [])],
        cwd=str(cwd or FIG_ROOT), env=env,
    )
    print(f"=== {label}: exit {proc.returncode} ({time.time() - t0:.1f} s) ===", flush=True)
    return proc.returncode == 0


def main() -> int:
    steps = [
        ("Figure 3 source table from manual labels", FIG_ROOT / "code" / "build_source_from_nb.py", None, FIG_ROOT),
        ("Figure 3 result tables (3B/3C/3D)", FIG_ROOT / "code" / "build_fig3_result_tables.py", None, FIG_ROOT),
        ("Figure S6 (S6B tables, panel, workbook)", FIG_ROOT / "Sfigure_6" / "run_all.py", None, FIG_ROOT / "Sfigure_6"),
        ("Figure S7 (S7A/S7B tables, panels, workbooks)", FIG_ROOT / "Sfigure_7" / "run_all.py", None, FIG_ROOT / "Sfigure_7"),
        ("Figure 3 panels (3B/3C/3D)", FIG_ROOT / "code" / "render_fig3_panels.py", None, FIG_ROOT),
        ("Figure 3 plotting workbooks", FIG_ROOT / "code" / "build_plot_data_workbooks.py",
         ["--panels", "Fig3B", "Fig3C", "Fig3D"], FIG_ROOT),
    ]
    failed: list[str] = []
    t0 = time.time()
    for label, script, args, cwd in steps:
        if not script.is_file():
            print(f"ERROR: missing {script}", file=sys.stderr)
            failed.append(label)
            break
        if not run_step(label, script, args, cwd):
            failed.append(label)
            break
    print(f"\nTotal time: {time.time() - t0:.1f} s")
    if failed:
        print("FAILED: " + ", ".join(failed), file=sys.stderr)
        return 1
    print("Figure 3: all statistical tables and panels completed successfully.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
