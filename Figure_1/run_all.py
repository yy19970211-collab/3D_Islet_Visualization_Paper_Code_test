#!/usr/bin/env python3
"""One-command reproduction of the Figure 1 statistical tables and panels.

Runs, in order:
  1. recompute_fig1_null.py      - Figure 1E equal-occupancy null (B=50,000, seed 20270211)
  2. make_result_tables.py       - Figure 1C/1D/1E tables and validation checks
  3. build_plot_workbooks.py     - Fig1C/Fig1D/Fig1E plot-data workbooks + panel READMEs
  4. render_fig1_panels.py       - Fig1C/Fig1D/Fig1E PDF/PNG/SVG
  5. Sfigure_2/run_all.py        - Figure S2 (FigS2) tables, workbook and render

Run from the package root or from Figure_1/:
    python Figure_1/run_all.py
    python run_all.py

Add --clean to delete the generated results tables and panel outputs first.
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

STEPS: list[tuple[str, str]] = [
    ("Regenerate Figure 1E equal-occupancy null", "code/recompute_fig1_null.py"),
    ("Build Figure 1 statistics and plotting tables", "code/make_result_tables.py"),
    ("Build Fig1C/Fig1D/Fig1E plot-data workbooks", "code/build_plot_workbooks.py"),
    ("Render Fig1C/Fig1D/Fig1E panels", "code/render_fig1_panels.py"),
    ("Run Sfigure_2 (FigS2) pipeline", "Sfigure_2/run_all.py"),
]

CLEAN_DIRS = [
    "results/tables",
    "results/panels",
    "Sfigure_2/results/tables",
    "Sfigure_2/results/panels",
]


def clean_outputs() -> None:
    for rel in CLEAN_DIRS:
        path = HERE / rel
        if path.exists():
            shutil.rmtree(path)
            print(f"removed {rel}", flush=True)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--clean",
        action="store_true",
        help="remove generated results tables and panel folders before running",
    )
    args = parser.parse_args(argv)

    print("=" * 78, flush=True)
    print("Figure 1 reproduction", flush=True)
    print(f"Figure_1 root: {HERE}", flush=True)
    print(f"Python       : {sys.version.split()[0]}", flush=True)
    print("=" * 78, flush=True)
    if args.clean:
        clean_outputs()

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
    print("All Figure 1 steps completed successfully.", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
