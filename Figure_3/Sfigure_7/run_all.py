"""Reproduce the Figure S7 statistical tables and panels (S7A, S7B).

Runs:
  1. radial-shell-matched kNN K-score (k = 1, 3, 5, 10, 30);
  2. manual-vs-automated agreement table;
  3. slow-oscillation QC table from the minimal raw ablation inputs;
  4. authoritative S7 result tables;
  5. S7A per-islet WIS panel tables;
  6. FigS7A/FigS7B panel renders;
  7. FigS7A/FigS7B plotting workbooks;
  8. cleanup of the ``work/`` intermediate directory.

The renderer cross-checks S7A against Figure 3C's per-islet target table; if that
table is absent, the Figure 3 result-table builder is run first.

Usage (from anywhere):
    python Figure_3/Sfigure_7/run_all.py
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

S7 = Path(__file__).resolve().parent
FIG_ROOT = S7.parent
WORK = S7 / "work"
PYTHON = sys.executable


def run_step(label: str, script: Path, args: list[str] | None = None) -> bool:
    print(f"\n=== {label} ===", flush=True)
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    t0 = time.time()
    proc = subprocess.run([PYTHON, "-B", str(script), *(args or [])], cwd=str(S7), env=env)
    print(f"=== {label}: exit {proc.returncode} ({time.time() - t0:.1f} s) ===", flush=True)
    return proc.returncode == 0


def main() -> int:
    c3_table = FIG_ROOT / "results" / "tables" / "3C_targeted_site_per_islet.csv"
    if not c3_table.is_file():
        print("Figure 3C table missing; building Figure 3 result tables first.", flush=True)
        if not run_step("Figure 3 prerequisite tables", FIG_ROOT / "code" / "build_fig3_result_tables.py"):
            print("FAILED: Figure 3 prerequisite tables", file=sys.stderr)
            return 1

    # Start from a clean intermediate directory.
    shutil.rmtree(WORK, ignore_errors=True)

    steps = [
        ("S7B K-score", S7 / "code" / "fig3_knn_scores.py", None),
        ("S7B manual-vs-automated", S7 / "code" / "fig3_manual_vs_auto.py", None),
        ("S7 slow-oscillation QC", S7 / "code" / "build_slow_qc.py", None),
        ("S7 result tables", S7 / "code" / "S7_build_result_tables.py", None),
        ("S7A panel tables", S7 / "code" / "figS6_WIS_complete_panels.py", None),
        ("S7 panels (S7A/S7B)", S7 / "code" / "render_figs7_panels.py", None),
        ("S7 plotting workbooks", FIG_ROOT / "code" / "build_plot_data_workbooks.py",
         ["--panels", "FigS7A", "FigS7B"]),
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
        print(f"Intermediate files kept for inspection: {WORK}", file=sys.stderr)
        return 1

    shutil.rmtree(WORK, ignore_errors=True)
    print("Figure S7: tables and panels completed successfully (work/ cleaned).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
