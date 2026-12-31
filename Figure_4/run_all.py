"""Figure 4 — one-command rerun of all Figure 4 statistics and panels.

Covers:
  * main Figure 4 panels: Fig4D, Fig4E, Fig4F, Fig4C
  * supplementary figures: Sfigure_8 (FigS8C, FigS8D, FigS8E), Sfigure_9 (FigS9),
    Sfigure_10 (FigS10), Sfigure_11 (FigS11A, FigS11B)
  * all flat result tables under Figure_4/results/tables/ and
    Figure_4/Sfigure_{8,9,10,11}/results/tables/
  * every panel folder: <PanelID>.{pdf,png,svg} + <PanelID>_plot_data.xlsx

Inputs (read-only, shared in Simplified_Code_SI/):
  * manual_labels/source/Figure_4/*.nb, *.xlsx   (4D source labels)
  * manual_labels/derived/*.csv                  (shared manual-label tables)
  * Figure_4/data/4E_4F_S9_S10_S11/data/...      (shared S11 NPZ + cohort manifests)
  * Figure_4/Sfigure_8/data/<condition>/delta_calcium.mat  (S8 / Fig4C inputs)

S8 needs Mathematica for the wavelet step.  By default it is run; pass
``--reuse-wavelet`` to reuse existing Sfigure_8/work/*/burst_all.csv, or
``--wolfram <path>`` to point at a specific wolfram.exe / wolframscript.exe.

Usage:
    python Figure_4/run_all.py
    python Figure_4/run_all.py --reuse-wavelet
    python Figure_4/run_all.py --wolfram "C:/Program Files/Wolfram Research/Mathematica/13.2/wolfram.exe"
"""
from __future__ import annotations

import argparse
import os
import subprocess
import sys
from pathlib import Path

FIG4 = Path(__file__).resolve().parent
CODE = FIG4 / "code"


def run(label: str, script: Path, extra: list[str] | None = None) -> None:
    print("\n" + "=" * 80, flush=True)
    print(f"[{label}] {script.relative_to(FIG4)}", flush=True)
    print("=" * 80, flush=True)
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["PYTHONIOENCODING"] = "utf-8"
    env["PYTHONUTF8"] = "1"
    subprocess.run([sys.executable, str(script), *(extra or [])], check=True, env=env)


def main() -> None:
    ap = argparse.ArgumentParser(description="Rerun Figure 4 statistics and panels.")
    ap.add_argument("--reuse-wavelet", action="store_true",
                    help="Reuse existing Sfigure_8/work/*/burst_all.csv (skip Mathematica).")
    ap.add_argument("--wolfram", default=None, help="Path to wolfram.exe or wolframscript.exe.")
    args = ap.parse_args()

    for d in (FIG4 / "results" / "tables", FIG4 / "results" / "panels",
              FIG4 / "Sfigure_9" / "results" / "tables",
              FIG4 / "Sfigure_10" / "results" / "tables",
              FIG4 / "Sfigure_11" / "results" / "tables",
              FIG4 / "Sfigure_8" / "results" / "tables"):
        d.mkdir(parents=True, exist_ok=True)

    # --- main Figure 4: 4E/F, 4D ---
    run("4E/F manual occupancy", CODE / "fig4_drug_analysis.py")
    run("4E/F robustness & sensitivity", CODE / "fig4_robustness.py")
    run("4D site frequency", CODE / "4D" / "analysis" / "plot_islet_1_3_frequency.py")
    run("4D manual origin labels", CODE / "4D" / "fig4D_manual_labels.py")
    run("Fig4D/E/F render + workbooks", CODE / "render_fig4_panels.py")

    # --- supplementary S9, S10, S11 ---
    run("S9 GCG per-islet probabilities + panel", FIG4 / "Sfigure_9" / "run_all.py")
    run("S10 CYN per-islet probabilities + panel", FIG4 / "Sfigure_10" / "run_all.py")
    run("S11 automatic readouts + panels", FIG4 / "Sfigure_11" / "run_all.py")

    # --- S8 / Fig4C: wavelet (Mathematica) + peak analysis + panels ---
    s8_args = []
    if args.reuse_wavelet:
        s8_args.append("--reuse-wavelet")
    if args.wolfram:
        s8_args += ["--wolfram", args.wolfram]
    run("S8 / Fig4C + FigS8C-E pipeline", FIG4 / "Sfigure_8" / "run_all.py", s8_args)

    print("\nAll Figure 4 / S8 / S9 / S10 / S11 tables and panels regenerated.", flush=True)


if __name__ == "__main__":
    main()
