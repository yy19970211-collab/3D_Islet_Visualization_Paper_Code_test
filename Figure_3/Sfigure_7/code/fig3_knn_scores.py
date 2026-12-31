"""Fig.S7B - radial-shell-matched kNN proximity of wave origins to targeted cells.

Target = the laser-ablated ("killed") delta cells.  For a wave-origin set O:

    local[i]  = mean distance from cell i to its k nearest killed cells
    expect[j] = mean local over all cells in radial shell j
                (Mahalanobis percentile of physical coordinates, NBIN = 20)
    score     = log( mean(expect[shell(O)]) / mean(local[O]) )      per wave
    islet     = median over waves, paired pre -> post

Inputs - under Sfigure_7/data/machine/:
    position.mat            N x 3 cell coordinates (x,y in um; z in plane index)
    geometry/ablation.csv   per-islet true z step (z_step_um) from the 3D geometry
    cells.mat               `killed` label
    10G_1_round_rlt.mat     pre-ablation wave origins
    10G_abla_rlt.mat        post-ablation wave origins
    (one record per annotated oscillation; slow oscillations have already been
     removed and are stored as empty records)
    The cohort list is read from the shared manual-label workbook
    manual_labels/source/Figure_3/laser_ablation_original.xlsx.

Intermediate outputs (written to ``Sfigure_7/work/``, cleaned after run_all):
    fig3_knn_islet_scores.csv
    fig3_knn_statistics.csv

The input matrices live in ``Sfigure_7/data/machine/data/``.  Paths are resolved
from this file, so the script can be run from anywhere::

    python Figure_3/Sfigure_7/code/fig3_knn_scores.py
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
import scipy.io as sio
from scipy.spatial import cKDTree
from scipy.stats import ttest_rel, wilcoxon

K_LIST = [1, 3, 5, 10, 30]
NBIN = 20
EPS = 1e-9

FIG_ROOT = Path(__file__).resolve().parents[2]
S7 = FIG_ROOT / "Sfigure_7"
MACHINE = S7 / "data" / "machine"
DATA = MACHINE / "data"
WORK = S7 / "work"
RES = WORK
ZSTEP_CSV = MACHINE / "geometry" / "ablation.csv"
COHORT_XLSX = (FIG_ROOT.parent / "manual_labels" / "source" / "Figure_3"
               / "laser_ablation_original.xlsx")


def load_z_steps() -> dict[str, float]:
    """Per-islet true z spacing (um) from Geometry/ablation.csv.

    The raw position.mat z coordinate is a plane index.  This function supplies
    the per-islet measured z_step_um for conversion to um; x/y are already in um
    and are not scaled.
    """
    d = pd.read_csv(ZSTEP_CSV)
    if not {"islet", "z_step_um"}.issubset(d.columns):
        raise ValueError(f"unexpected z-step columns in {ZSTEP_CSV}: {list(d.columns)}")
    if d["islet"].duplicated().any():
        raise ValueError("duplicated islet in z-step table")
    zs = {str(r.islet): float(r.z_step_um) for r in d.itertuples()}
    if any((not np.isfinite(v)) or v <= 0 for v in zs.values()):
        raise ValueError("non-positive or non-finite z_step_um")
    return zs


# --------------------------------------------------------------------------- io
def load_var(path, name="Expression1"):
    """Load a named variable from a .mat file (default: the pipeline export)."""
    return sio.loadmat(str(path))[name]


def load_first(path):
    """Load the first variable of a .mat file (position.mat stores `position`)."""
    mat = sio.loadmat(str(path))
    return mat[next(k for k in mat if not k.startswith("__"))]


def killed_cells(path):
    """0-based indices of the ablated (`killed`) delta cells."""
    mat = sio.loadmat(str(path))
    return np.where(np.ravel(mat["killed"]).astype(int) == 1)[0]


def origin_cells(record):
    """Cell indices (0-based) of one oscillation's wave origin.

    An empty record means the oscillation carries no wave origin: either no wave
    was detected, or it was a slow oscillation and was dropped upstream.
    """
    ori = np.asarray(record)
    if ori.size == 0:
        return np.zeros(0, dtype=int)
    if ori.dtype.kind == "O":
        clusters = [np.ravel(z).astype(int) for z in ori.ravel() if np.ravel(z).size]
    else:
        clusters = [np.ravel(ori).astype(int)]
    if not clusters:
        return np.zeros(0, dtype=int)
    return np.unique(np.concatenate(clusters)) - 1          # exported 1-based


def wave_origins(path):
    """All non-empty wave-origin sets of one phase, as 0-based index arrays."""
    rlt = load_var(path)
    return [c for c in (origin_cells(rlt[i, 0]) for i in range(rlt.shape[0])) if c.size]


def cohort():
    """The 18 islets present in both the automated pipeline and the manual table."""
    sheet = openpyxl.load_workbook(COHORT_XLSX, data_only=True)["Sheet1"]
    return {row[0] for row in sheet.iter_rows(min_row=2, values_only=True) if row[0]}


# ------------------------------------------------------------------------ metric
def radial_percentile(P):
    """Percentile rank of each cell's Mahalanobis radius (0 = centre, 1 = rim)."""
    C = P - P.mean(0)
    inv = np.linalg.pinv(np.cov(C, rowvar=False))
    r = np.sqrt(np.einsum("ij,jk,ik->i", C, inv, C))
    q = np.empty(len(P))
    q[np.argsort(r)] = np.arange(len(P)) / (len(P) - 1)
    return q


def knn_distance(P, target, k):
    """Mean distance of every cell to its k nearest target cells."""
    dd = cKDTree(P[target]).query(P, k=min(k + 1, len(target)))[0]
    if dd.ndim == 1:
        dd = dd[:, None]
    is_target = np.zeros(len(P), dtype=bool)
    is_target[target] = True
    out = np.empty(len(P))
    for i, row in enumerate(dd):
        r = row[np.isfinite(row)]
        if is_target[i] and r.size and r[0] < 1e-9:        # drop self-distance
            r = r[1:]
        r = r[:k]
        out[i] = r.mean() if r.size else np.nan
    return out


def proximity_score(P, origins, target, q, k):
    """Median over waves of log(expected / observed proximity to the target cells)."""
    local = knn_distance(P, target, k)
    shell = np.minimum((q * NBIN).astype(int), NBIN - 1)

    expect = np.full(NBIN, np.nan)
    for j in range(NBIN):
        vals = local[shell == j]
        if vals.size:
            expect[j] = np.nanmean(vals)
    good = np.flatnonzero(np.isfinite(expect))
    expect = np.interp(np.arange(NBIN), good, expect[good])

    per_wave = [np.log((np.nanmean(expect[shell[o]]) + EPS) / (np.nanmean(local[o]) + EPS))
                for o in origins]
    return float(np.median(per_wave)) if per_wave else np.nan


# -------------------------------------------------------------------------- main
def main():
    RES.mkdir(parents=True, exist_ok=True)
    keep = cohort()
    zsteps = load_z_steps()
    rows = []
    for islet_dir in sorted(DATA.glob("Islet_*")):
        islet = islet_dir.name
        if islet not in keep or not (islet_dir / "10G_abla_rlt.mat").exists():
            continue

        P = np.asarray(load_first(islet_dir / "position.mat")).squeeze().astype(float)
        if islet not in zsteps:
            raise ValueError(f"{islet}: no z_step_um entry in {ZSTEP_CSV}")
        zstep = zsteps[islet]
        T = P * np.array([1.0, 1.0, zstep])
        killed = killed_cells(islet_dir / "cells.mat")
        if killed.size == 0:
            continue

        pre = wave_origins(islet_dir / "10G_1_round_rlt.mat")
        post = wave_origins(islet_dir / "10G_abla_rlt.mat")
        for name, origins in (("pre", pre), ("post", post)):
            if origins and max(o.max() for o in origins) >= len(P):
                raise ValueError(f"{islet} {name}: wave-origin index out of range")

        q = radial_percentile(T)
        for k in K_LIST:
            rows.append(dict(
                islet=islet, k=k, n_cells=len(P), n_killed=len(killed),
                z_step_um=zstep,
                n_waves_pre=len(pre), n_waves_post=len(post),
                score_pre=proximity_score(T, pre, killed, q, k),
                score_post=proximity_score(T, post, killed, q, k),
            ))

    df = pd.DataFrame(rows)
    df["delta"] = df.score_post - df.score_pre
    df.to_csv(RES / "fig3_knn_islet_scores.csv", index=False, lineterminator="\n")

    stats = []
    for k in K_LIST:
        d = df[df.k == k]
        before, after = d.score_pre.values, d.score_post.values
        stats.append(dict(
            k=k, n=len(d),
            mean_pre=before.mean(), mean_post=after.mean(),
            mean_change=(after - before).mean(),
            p_ttest=ttest_rel(after, before)[1],
            p_wilcoxon=wilcoxon(after, before)[1],
            down=int((after < before).sum()),
        ))
    table = pd.DataFrame(stats)
    table.to_csv(RES / "fig3_knn_statistics.csv", index=False, lineterminator="\n")

    print(table.to_string(index=False))
    print(f"\nwrote {RES / 'fig3_knn_islet_scores.csv'}")
    print(f"wrote {RES / 'fig3_knn_statistics.csv'}")


if __name__ == "__main__":
    main()
