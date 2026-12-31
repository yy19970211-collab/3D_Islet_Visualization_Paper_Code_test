"""Run the S8 / Fig. 4C analysis from the delta-only delta_calcium.mat inputs.

Stages
------
1. Prepare the condition-specific fast-component inputs from delta_calcium.mat.
2. Mathematica: extract the fast component (CWT octaves 1-8) for the 10G and
   drug windows.
3. Python: peak detection, manual-QC filtering, primary statistics and the
   pre-specified sensitivity checks.
4. Render Fig. 4C and Fig. S8C-E from the analysis tables (+ plot-data workbooks).

Usage
-----
    python Sfigure_8/run_all.py
    python Sfigure_8/run_all.py --reuse-wavelet
    python Sfigure_8/run_all.py --wolfram "C:/Program Files/Wolfram Research/Mathematica/13.2/wolfram.exe"

Outputs
-------
    results/tables/                 8 flat result CSVs
    results/panels/FigS8C, FigS8D, FigS8E/   pdf/png/svg + plot-data xlsx
    ../results/panels/Fig4C/        Fig. 4C panel (pdf/png/svg + plot-data xlsx)
    work/                           run-time wavelet intermediates (not shipped)
"""
from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.io import loadmat, savemat

ROOT = Path(__file__).resolve().parent          # Figure_4/Sfigure_8
CODE = ROOT / "code"
sys.path.insert(0, str(CODE))

from s8_config import (  # noqa: E402
    CONDITIONS,
    FIG4_PANELS_DIR,
    PANELS_DIR,
    RESULTS_DIR,
    WORK_DIR,
)


def find_wolfram(explicit: str | None) -> Path:
    candidates = [
        explicit,
        os.environ.get("WOLFRAM_EXE"),
        r"C:\Program Files\Wolfram Research\Mathematica\13.2\wolfram.exe",
        shutil.which("wolfram.exe"),
        shutil.which("wolframscript.exe"),
    ]
    for item in candidates:
        if item and Path(item).exists():
            return Path(item)
    raise SystemExit(
        "Wolfram engine not found. Install Mathematica/Wolfram Engine or pass "
        "--wolfram <path-to-wolfram.exe/wolframscript.exe>."
    )


def prepare_fast_component_inputs() -> None:
    """Create the clean CYN/1uM inputs in work/ and report raw input shapes."""
    WORK_DIR.mkdir(parents=True, exist_ok=True)
    for cfg in CONDITIONS:
        raw_path = ROOT / cfg["raw_rel"]
        raw = loadmat(raw_path)["Expression1"]
        if raw.ndim != 2:
            raise RuntimeError(f"{raw_path}: expected a 2-D matrix")
        n_recorded, n_frames = raw.shape
        n_manual = len(cfg["manual_qc_excluded"])
        print(f"[prepare] {cfg['label']}: delta_calcium.mat {n_recorded} x {n_frames}; manual QC list {n_manual}")
        if cfg["wavelet_input"] == "clean":
            ids = [c for c in range(1, n_recorded + 1) if c not in cfg["manual_qc_excluded"]]
            clean = raw[[c - 1 for c in ids], :]
            out_dir = WORK_DIR / cfg["key"]
            out_dir.mkdir(parents=True, exist_ok=True)
            savemat(out_dir / "delta_calcium_clean.mat", {"Expression1": clean})
            pd.DataFrame({"cell": ids}).to_csv(out_dir / "kept_cell_ids.csv", index=False)
            print(f"[prepare] {cfg['key']}: wrote clean fast-component input with {len(ids)} cells")
        else:
            (WORK_DIR / cfg["key"]).mkdir(parents=True, exist_ok=True)


def run_wavelet(wolfram: Path) -> None:
    """Run the Mathematica fast-component extraction and validate output shapes."""
    script = CODE / "wavelet_fast_component.wl"
    log_path = WORK_DIR / "wavelet.log"
    if wolfram.name.lower() == "wolframscript.exe":
        cmd = [str(wolfram), "-file", str(script)]
    else:
        cmd = [str(wolfram), "-noprompt", "-script", str(script)]
    print("[wavelet] running:", " ".join(cmd))
    with log_path.open("w", encoding="utf-8") as log:
        proc = subprocess.run(cmd, cwd=str(ROOT), stdout=log, stderr=subprocess.STDOUT)
    text = log_path.read_text(encoding="utf-8", errors="replace")
    if proc.returncode != 0 or "ALL DONE" not in text:
        print(text[-4000:], file=sys.stderr)
        raise SystemExit(f"[wavelet] Mathematica failed (exit {proc.returncode}); see {log_path}")
    print("[wavelet] Mathematica completed; log:", log_path)

    # Validate shape against the declared input rows and the raw frame count.
    for cfg in CONDITIONS:
        raw = loadmat(ROOT / cfg["raw_rel"])["Expression1"]
        if cfg["wavelet_input"] == "raw":
            expected_rows = raw.shape[0]
        else:
            expected_rows = raw.shape[0] - len(cfg["manual_qc_excluded"])
        burst_path = WORK_DIR / cfg["key"] / "burst_all.csv"
        if not burst_path.exists():
            raise SystemExit(f"[wavelet] missing output: {burst_path}")
        burst = np.loadtxt(burst_path, delimiter=",")
        if burst.shape != (expected_rows, raw.shape[1]):
            raise SystemExit(
                f"[wavelet] {cfg['key']}: unexpected burst shape {burst.shape}; "
                f"expected {(expected_rows, raw.shape[1])}"
            )
        print(f"[wavelet] {cfg['key']}: burst_all {burst.shape[0]} x {burst.shape[1]}")


def run_step(label: str, script: str) -> None:
    path = CODE / script
    print(f"[{label}] running {script}")
    subprocess.run([sys.executable, str(path)], cwd=str(ROOT), check=True)


def main() -> None:
    parser = argparse.ArgumentParser(description="Run the S8 / Fig. 4C pipeline.")
    parser.add_argument("--reuse-wavelet", action="store_true",
                        help="Reuse existing work/*/burst_all.csv files (skip Mathematica).")
    parser.add_argument("--wolfram", default=None, help="Path to wolfram.exe or wolframscript.exe.")
    parser.add_argument("--skip-figures", action="store_true", help="Skip figure rendering.")
    args = parser.parse_args()

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    PANELS_DIR.mkdir(parents=True, exist_ok=True)
    FIG4_PANELS_DIR.mkdir(parents=True, exist_ok=True)
    WORK_DIR.mkdir(parents=True, exist_ok=True)

    if not args.reuse_wavelet:
        prepare_fast_component_inputs()
        run_wavelet(find_wolfram(args.wolfram))
    else:
        for cfg in CONDITIONS:
            path = WORK_DIR / cfg["key"] / "burst_all.csv"
            if not path.exists():
                raise SystemExit(f"--reuse-wavelet requested but {path} is missing")
        print("[wavelet] reusing existing work/*/burst_all.csv")

    run_step("analysis", "analyze_s8_peak.py")
    if not args.skip_figures:
        run_step("figures", "render_figures.py")

    print("\nS8 / Fig. 4C pipeline completed.")
    print("  tables:", RESULTS_DIR)
    print("  panels:", PANELS_DIR, "and", FIG4_PANELS_DIR / "Fig4C")


if __name__ == "__main__":
    main()
