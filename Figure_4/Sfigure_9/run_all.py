r"""Figure S9 — run GCG per-islet probability tables and the S9 panel.

Order:
  1. code/fig4_per_islet_probabilities.py  per-islet site probabilities + statistics
  2. code/render_figs9.py                  FigS9 panel + plot-data workbook

Run:  python Figure_4/Sfigure_9/run_all.py
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

SF = Path(__file__).resolve().parent
CODE = SF / "code"


def run(label, script):
    print("\n" + "=" * 80, flush=True)
    print(f"[{label}] {script.relative_to(SF)}", flush=True)
    print("=" * 80, flush=True)
    subprocess.run([sys.executable, str(script)], check=True)


def main():
    run("S9 per-islet probabilities", CODE / "fig4_per_islet_probabilities.py")
    run("S9 rendered panel", CODE / "render_figs9.py")
    print("\nS9 tables and panel regenerated.", flush=True)


if __name__ == "__main__":
    main()
