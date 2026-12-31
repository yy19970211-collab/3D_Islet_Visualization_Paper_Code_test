#!/usr/bin/env python3
"""Figure S4B/D reproduction entry point.

Runs the shared Figure 2 chain for this supplementary figure and verifies the
outputs (tables + rendered panel).  The shared statistical code lives in
``../code/`` and the shared inputs in ``../data/``; this figure's results are
written to ``Sfigure_4/results/tables/`` and ``Sfigure_4/results/panels/``.

Run from the package root (Simplified_Code_SI):
    python Figure_2/Sfigure_4/run_all.py
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
FIG2 = HERE.parents[1]
ROOT = FIG2.parent


def main() -> int:
    cmd = [sys.executable, str(FIG2 / "run_all.py"), "--set", "S4"]
    print("Running:", " ".join(cmd), flush=True)
    return subprocess.run(cmd, cwd=ROOT).returncode


if __name__ == "__main__":
    raise SystemExit(main())
