#!/usr/bin/env python3
"""One-command reproduction of the Figure S2 (FigS2) tables, workbook and panel.

Requires the Figure 1 tables (``Figure_1/results/tables/``), in particular
``Fig1E_equal_occupancy_null.csv``.  Run ``Figure_1/run_all.py`` first, or run
this script after the Figure 1 tables already exist.

Run from the package root, from Figure_1/, or from Sfigure_2/:
    python Figure_1/Sfigure_2/run_all.py
    python run_all.py
"""
from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIG_ROOT = HERE.parent

STEPS: list[tuple[str, str]] = [
    ("Build Figure S2 statistics and plotting tables", "code/make_s2_result_tables.py"),
    ("Build FigS2 plot-data workbook", "code/build_plot_workbooks.py"),
    ("Render FigS2 panel", "code/render_FigS2.py"),
]

CLEAN_DIRS = ["results/tables", "results/panels"]


def clean_outputs() -> None:
    for rel in CLEAN_DIRS:
        path = HERE / rel
        if path.exists():
            shutil.rmtree(path)
            print(f"removed Sfigure_2/{rel}", flush=True)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--clean",
        action="store_true",
        help="remove generated S2 results tables and panel folder before running",
    )
    args = parser.parse_args(argv)

    print("=" * 78, flush=True)
    print("Figure S2 reproduction", flush=True)
    print(f"Sfigure_2 root: {HERE}", flush=True)
    print(f"Python        : {sys.version.split()[0]}", flush=True)
    print("=" * 78, flush=True)
    if args.clean:
        clean_outputs()

    required = FIG_ROOT / "results" / "tables" / "Fig1E_equal_occupancy_null.csv"
    if not required.exists():
        print("ERROR: Figure 1 tables are missing.", flush=True)
        print(f"       Expected: {required}", flush=True)
        print("       Run `python Figure_1/run_all.py` first.", flush=True)
        return 2

    failed: list[tuple[str, int]] = []
    t0 = time.time()
    for i, (label, rel) in enumerate(STEPS, start=1):
        script = HERE / rel
        print(f"\n[{i:02d}/{len(STEPS)}] {label}: {rel}", flush=True)
        if not script.exists():
            print(f"FAILED: missing script {script}", flush=True)
            failed.append((label, 2))
            continue
        env = dict(os.environ)
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        result = subprocess.run([sys.executable, str(script)], cwd=HERE, env=env)
        if result.returncode != 0:
            failed.append((label, result.returncode))
            print(f"FAILED: {label} (exit {result.returncode})", flush=True)

    print("\n" + "=" * 78, flush=True)
    print(f"Completed {len(STEPS)} steps in {time.time() - t0:.1f}s", flush=True)
    if failed:
        print("FAILED STEPS:", flush=True)
        for label, code in failed:
            print(f"  - {label}: exit {code}", flush=True)
        return 1
    print("All Figure S2 steps completed successfully.", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
