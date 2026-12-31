#!/usr/bin/env python3
"""Reproduce all Figure 2 statistics tables and rendered panels.

Run from the package root (Simplified_Code_SI):
    python Figure_2/run_all.py

Default: recompute every Figure 2 / Sfigure_3 / Sfigure_4 / Sfigure_5 table
from the shipped inputs, re-render the six statistical panels, and verify the
outputs.

Subsets:
    python Figure_2/run_all.py --set main   # Fig2C + Fig2D (+ upstream tables)
    python Figure_2/run_all.py --set S3B    # FigS3B
    python Figure_2/run_all.py --set S4     # FigS4B/D (+ upstream tables)
    python Figure_2/run_all.py --set S5     # FigS5 (+ upstream tables)
The subset entries are wrappers used by Sfigure_3/4/5/run_all.py.

Requirements: Python 3.12 with numpy, pandas, scipy, matplotlib, openpyxl.
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve()
FIG2 = HERE.parent
ROOT = FIG2.parent


def plan(todo: str) -> list[tuple[str, list[str]]]:
    """Return the ordered (label, argv) steps for the requested subset."""
    steps: list[tuple[str, list[str]]] = []

    def add(label: str, *argv: str) -> None:
        steps.append((label, list(argv)))

    if todo in ("all", "main", "S4", "S5"):
        add("Figure 2 weighted manual metrics (Fig2C / S4B / S5)",
            "Figure_2/code/recompute_weighted_manual_metrics.py")
        add("Figure 2D / S4D radial K-score analysis",
            "Figure_2/code/2D/fig2_radial_analysis.py")

    if todo in ("all", "main"):
        add("Figure 2D / S4D fast-input manifest",
            "Figure_2/code/2D/build_fig2_fast_input_manifest.py")

    if todo in ("all", "S3B"):
        add("Figure S3B raw ROI-mean CSVs -> 3x22 correlation matrix",
            "Figure_2/code/S3B/recompute_S3B_from_raw.py")

    if todo == "all":
        add("Supporting tables (K-score / S3B)",
            "Figure_2/code/build_supporting_tables.py")
    elif todo == "main":
        add("Supporting K-score tables (Fig2D)",
            "Figure_2/code/build_supporting_tables.py", "--only", "k")
    elif todo == "S3B":
        add("Supporting S3B tables",
            "Figure_2/code/build_supporting_tables.py", "--only", "s3")
    elif todo == "S4":
        add("Supporting K-score tables",
            "Figure_2/code/build_supporting_tables.py", "--only", "k")
    elif todo == "S5":
        add("Supporting K-score tables (for family checks)",
            "Figure_2/code/build_supporting_tables.py", "--only", "k")

    if todo in ("all", "main", "S4", "S5"):
        add("Holm family checks (Fig2C / Fig2D / FigS5)",
            "Figure_2/code/build_family_checks.py")

    wb_args = {
        "all": [],
        "main": ["--only", "Fig2C", "Fig2D"],
        "S3B": ["--only", "FigS3B"],
        "S4": ["--only", "FigS4B", "FigS4D"],
        "S5": ["--only", "FigS5"],
    }[todo]
    add("Build plot-data workbooks from results/tables",
        "Figure_2/code/build_plot_workbooks.py", *wb_args)

    if todo in ("all", "main"):
        add("Render Fig2C and Fig2D", "Figure_2/code/render/render_fig2_panels.py")
    if todo in ("all", "S3B"):
        add("Render FigS3B", "Figure_2/code/render/render_figS3B.py")
    if todo in ("all", "S4"):
        add("Render FigS4B and FigS4D",
            "Figure_2/code/render/render_figS4_panels.py")
    if todo in ("all", "S5"):
        add("Render FigS5", "Figure_2/code/render/render_figS5.py")

    add("Verify outputs",
        "Figure_2/code/verify_package.py", "--set", "all" if todo == "all" else todo)
    return steps


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--set", choices=["all", "main", "S3B", "S4", "S5"],
                        default="all", help="Which subset to run (default: all).")
    args = parser.parse_args(argv)

    steps = plan(args.set)
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["PYTHONIOENCODING"] = "utf-8"

    print(f"Figure 2 reproduction set={args.set}: {len(steps)} steps, package root={ROOT}")
    t0 = time.time()
    failed: list[tuple[str, int]] = []
    for i, (label, argv) in enumerate(steps, 1):
        script = ROOT / argv[0]
        print(f"\n[{i:02d}/{len(steps)}] {label}")
        print(f"        python {argv[0]}" + (" " + " ".join(argv[1:]) if len(argv) > 1 else ""), flush=True)
        ts = time.time()
        r = subprocess.run([sys.executable, str(script), *argv[1:]], cwd=ROOT, env=env)
        if r.returncode != 0:
            failed.append((label, r.returncode))
            print(f"FAILED: {label} (exit {r.returncode})", flush=True)
        else:
            print(f"        done in {time.time() - ts:.1f}s", flush=True)

    print(f"\nCompleted {len(steps)} steps in {time.time() - t0:.1f}s")
    if failed:
        print("FAILED STEPS:")
        for label, rc in failed:
            print(f"  - {label}: exit {rc}")
        return 1
    print("All Figure 2 reproduction steps completed successfully.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
