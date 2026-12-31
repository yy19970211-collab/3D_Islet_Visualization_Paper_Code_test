"""Shared configuration for the S8 / Fig. 4C dispersed delta-cell pipeline.

The only raw input files are the three delta-cell-only
``delta_calcium.mat`` matrices under ``data/``.  All other files are code,
derived analysis results or rendered panel outputs.

Layout (this package):
    Sfigure_8/
      run_all.py            entry point (wavelet + peak analysis + panels)
      code/                 this configuration, Mathematica wavelet script, analysis, renderer
      data/<condition>/delta_calcium.mat
      work/                 generated at run time (wavelet fast components); not shipped
      results/tables/       flat result CSVs
      results/panels/<PanelID>/  FigS8C, FigS8D, FigS8E (pdf/png/svg + plot-data xlsx)
    Figure_4/results/panels/Fig4C/   Fig. 4C panel (rendered by this pipeline)

Analysis windows (1 frame = 1 s):
    10 mM glucose: frames 1201-2400 (0-based 1200:2400)
    drug:          frames 3001-4200 (0-based 3000:4200)
The first 600 s of each 1800-s condition is discarded as the solution-switch
transient.  3G is not used by the primary or sensitivity period analyses and
is not processed here.
"""
from __future__ import annotations

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]          # Figure_4/Sfigure_8
FIG4 = ROOT.parent                                  # Figure_4
DATA_DIR = ROOT / "data"
WORK_DIR = ROOT / "work"
RESULTS_DIR = ROOT / "results" / "tables"
PANELS_DIR = ROOT / "results" / "panels"
FIG4_PANELS_DIR = FIG4 / "results" / "panels"       # Fig. 4C lives here

# Peak detection on the wavelet fast component (same as the frozen analysis):
# prominence = PROMINENCE_FACTOR * (max - min), minimum peak distance 20 s.
PROMINENCE_FACTOR = 0.25
MIN_PEAK_DISTANCE_S = 20.0
MIN_PEAKS_PER_WINDOW = 2

PEAK_SETTINGS = [
    (prom, dist)
    for prom in (0.20, 0.25, 0.30)
    for dist in (20, 10, 5)
]

# Manual trace-quality exclusions from the original analysis.  These are
# cell-level analysis QC decisions (not experimental design metadata).  They
# are kept in code so that the final analysis set can be reconstructed from
# the delta_calcium.mat inputs.  GCG exclusions are applied at the peak stage
# (the fast component is retained for the all-recorded-delta sensitivity);
# CYN exclusions are applied before the fast-component step.
CONDITIONS = [
    dict(
        key="100nM_GCG",
        label="100 nM GCG",
        treatment="100 nM GCG",
        drug_phase="10G+GCG",
        raw_rel="data/100nM_GCG/delta_calcium.mat",
        wavelet_input="raw",
        manual_qc_excluded={
            66, 72, 76, 78, 81, 88, 91, 93, 94, 98, 106, 120, 130,
            134, 135, 147, 159, 160, 177, 182, 186, 187, 188, 224, 225,
        },
        all_cell_mode="exact_all",
    ),
    dict(
        key="100nM_CYN",
        label="100 nM CYN",
        treatment="100 nM CYN",
        drug_phase="10G+CYN",
        raw_rel="data/100nM_CYN/delta_calcium.mat",
        wavelet_input="clean",
        manual_qc_excluded={5, 9, 23, 31, 57, 58, 64, 70, 77, 78, 82, 84, 85, 114, 115},
        all_cell_mode="approx_all",
    ),
    dict(
        key="1uM_GCG",
        label="1 uM GCG",
        treatment="1 uM GCG",
        drug_phase="10G+GCG",
        raw_rel="data/1uM_GCG/delta_calcium.mat",
        wavelet_input="clean",
        manual_qc_excluded=set(),
        all_cell_mode="exact_all",
    ),
]

# Unique-cell order in each delta_calcium.mat is 1..N.
PHASE_10G = ("10G", 1200, 2400)
PHASE_DRUG = ("drug", 3000, 4200)


def phases_for(cfg: dict):
    """Return the two analysis phases: 10G baseline and drug window."""
    return [PHASE_10G, (cfg["drug_phase"], PHASE_DRUG[1], PHASE_DRUG[2])]
