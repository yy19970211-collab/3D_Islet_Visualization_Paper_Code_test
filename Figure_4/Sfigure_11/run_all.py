r"""Figure S11 — run automatic readout tables (aux kNN, K-score, direction summary)
and the S11A/B panels.

Order:
  1. code/fig4_aux_knn.py            P_ori_auto per islet / k-sweep / alpha-sensitivity
  2. code/fig4_supp_metric_figures.py K-score and P_ori_auto statistics
  3. code/S11_direction_summary.py   manual vs auto vs K-score concordance
  4. code/render_figs11_panels.py    FigS11A/B panels + plot-data workbooks

Run:  python Figure_4/Sfigure_11/run_all.py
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
    run("S11 P_ori_auto (kNN)", CODE / "fig4_aux_knn.py")
    run("S11 K-score + metric stats", CODE / "fig4_supp_metric_figures.py")
    run("S11 direction summary", CODE / "S11_direction_summary.py")
    run("S11 rendered panels", CODE / "render_figs11_panels.py")
    print("\nS11 tables and panels regenerated.", flush=True)


if __name__ == "__main__":
    main()
