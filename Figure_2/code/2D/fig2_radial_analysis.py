"""Figure 2 radial-reference K-score — analysis package.

Figure 2 primary K-score:
  reference = all cells in the same Mahalanobis radial shell (NBIN=20)
  target-cell self-distance = excluded (matches Fig.3 / Fig.4 auxiliary)
  target populations = delta (delta-IF AND delta-Tdt double-positive), alpha, FRC
  k = 1..10 and 30

Inputs
------
Figure_2/data/Figure_2D/data/<cohort>/<islet>/{posi.mat, wave_origins_rlt.mat,
    delta_cells.csv, alpha_cells.csv, frc_cells.csv}
Figure_2/data/2D/z_step_um.csv

Outputs
-------
Figure_2/results/tables/fig2_radial_all_k_islet_scores.csv
Figure_2/results/tables/fig2_radial_statistics.csv
Figure_2/results/tables/fig2_radial_k5_summary.csv
Figure_2/results/tables/fig2_radial_sample_manifest.csv
Figure_2/results/tables/fig2_radial_self_kept_k5_scores.csv
Figure_2/results/tables/fig2_radial_self_kept_k5_statistics.csv
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io as sio
from scipy.spatial import cKDTree
from scipy.stats import t, ttest_rel, wilcoxon

HERE = Path(__file__).resolve()
FIG2 = HERE.parents[2]                       # .../Figure_2
DATA = FIG2 / "data" / "Figure_2D" / "data"
RES = FIG2 / "results" / "tables"
RES.mkdir(parents=True, exist_ok=True)

K_LIST = list(range(1, 11)) + [30]
K_SENS = list(range(1, 11))
NBIN = 20
EPS = 1e-12
TYPES = {
    "delta": "delta_cells.csv",
    "alpha": "alpha_cells.csv",
    "frc": "frc_cells.csv",
}
PAIRS = [
    ("delta", "alpha"),
    ("delta", "frc"),
    ("frc", "alpha"),
]


def load_positions(path: Path) -> np.ndarray:
    mat = sio.loadmat(path)
    key = "Expression1" if "Expression1" in mat else next(k for k in mat if not k.startswith("__"))
    return np.squeeze(np.asarray(mat[key], dtype=float)).astype(float)


def load_indices(path: Path) -> np.ndarray:
    return np.atleast_1d(np.loadtxt(path, dtype=int)).astype(int) - 1


def parse_events(path: Path) -> list[np.ndarray]:
    """Return one 0-based array of union WI-cluster cells per non-empty wave."""
    x = sio.loadmat(path)["Expression1"]
    events: list[np.ndarray] = []
    for ev in x:
        a = np.asarray(ev[0])
        if a.dtype.kind == "O":
            cls = [np.ravel(z).astype(int) - 1 for z in a.ravel() if np.ravel(z).size]
        else:
            z = np.ravel(a).astype(int) - 1
            cls = [z] if z.size else []
        cls = [c for c in cls if c.size]
        if not cls:
            continue
        u = np.unique(np.concatenate(cls))
        if u.size:
            events.append(u)
    return events


def radial_pct(P: np.ndarray) -> np.ndarray:
    """Mahalanobis radial percentile in [0, 1], computed across all cells."""
    C = P - P.mean(0)
    inv = np.linalg.pinv(np.cov(C, rowvar=False))
    r = np.sqrt(np.einsum("ij,jk,ik->i", C, inv, C))
    order = np.argsort(r)
    q = np.empty(len(P), dtype=float)
    q[order] = np.arange(len(P)) / max(1, len(P) - 1)
    return q


def local_kdist(P: np.ndarray, ti: np.ndarray, k: int, drop_self: bool = True) -> np.ndarray:
    """Mean distance from every cell to its k nearest cells of type ti.

    drop_self=True is the primary Figure 2 definition: explicitly remove the
    zero self-distance for cells of the target type (matching Fig.3/Fig.4).
    drop_self=False keeps self-distance and is used only as a k=5 sensitivity check.
    """
    tree = cKDTree(P[ti])
    qk = min(k + 1 if drop_self else k, len(ti))
    dd = tree.query(P, k=qk)[0]
    if dd.ndim == 1:
        dd = dd[:, None]
    mask = np.zeros(len(P), dtype=bool)
    mask[ti] = True
    out = np.full(len(P), np.nan, dtype=float)
    for i, row in enumerate(dd):
        rr = row[np.isfinite(row)]
        if drop_self and mask[i] and len(rr) and rr[0] < 1e-9:
            rr = rr[1:]
        rr = rr[:k]
        if len(rr):
            out[i] = rr.mean()
    return out


def radial_score(
    P: np.ndarray,
    events: list[np.ndarray],
    ti: np.ndarray,
    k: int,
    drop_self: bool = True,
    nbin: int = NBIN,
) -> float:
    """Median over waves of log(radial-shell expectation / WI local distance)."""
    ld = local_kdist(P, ti, k, drop_self=drop_self)
    q = radial_pct(P)
    b = np.minimum((q * nbin).astype(int), nbin - 1)

    exp = np.full(nbin, np.nan, dtype=float)
    for j in range(nbin):
        z = ld[b == j]
        z = z[np.isfinite(z)]
        if z.size:
            exp[j] = z.mean()
    good = np.where(np.isfinite(exp))[0]
    if good.size == 0:
        return np.nan
    exp = np.interp(np.arange(nbin), good, exp[good])

    waves = []
    for un in events:
        obs = np.nanmean(ld[un])
        nul = np.nanmean(exp[b[un]])
        waves.append(np.log((nul + EPS) / (obs + EPS)))
    return float(np.median(waves)) if waves else np.nan


def compute_scores(drop_self: bool = True, k_list: list[int] | None = None) -> pd.DataFrame:
    k_list = K_LIST if k_list is None else k_list
    rows = []
    for batch in ["GCG", "CYN"]:
        batch_dir = DATA / batch
        for isl_dir in sorted(p for p in batch_dir.iterdir() if p.is_dir()):
            islet = isl_dir.name
            P = load_positions(isl_dir / "posi.mat")
            events = parse_events(isl_dir / "wave_origins_rlt.mat")
            idx = {name: load_indices(isl_dir / fn) for name, fn in TYPES.items()}
            mouse = f"{batch}_{islet.split('_')[1]}"
            for k in k_list:
                row = {
                    "batch": batch,
                    "islet": islet,
                    "mouse": mouse,
                    "k": k,
                    "n_cells": len(P),
                    "n_events": len(events),
                    "n_delta": len(idx["delta"]),
                    "n_alpha": len(idx["alpha"]),
                    "n_frc": len(idx["frc"]),
                }
                for name, ti in idx.items():
                    row[name] = radial_score(P, events, ti, k, drop_self=drop_self)
                rows.append(row)
    return pd.DataFrame(rows)


def paired_row(df: pd.DataFrame, a: str, b: str, level: str, k: int) -> dict:
    x = df[a].to_numpy(float)
    y = df[b].to_numpy(float)
    d = x - y
    n = len(d)
    sd = d.std(ddof=1)
    ci = t.interval(0.95, n - 1, loc=d.mean(), scale=sd / np.sqrt(n))
    tt = ttest_rel(x, y)
    try:
        wx_p = wilcoxon(x, y).pvalue
    except ValueError:
        wx_p = np.nan
    return {
        "level": level,
        "k": int(k),
        "comparison": f"{a}_vs_{b}",
        "n": n,
        "mean_A": x.mean(),
        "median_A": np.median(x),
        "mean_B": y.mean(),
        "median_B": np.median(y),
        "mean_difference": d.mean(),
        "median_difference": np.median(d),
        "ci95_low": ci[0],
        "ci95_high": ci[1],
        "cohen_dz": d.mean() / sd if sd else np.nan,
        "paired_t": tt.statistic,
        "paired_p": tt.pvalue,
        "wilcoxon_p": wx_p,
        "A_gt_B": int((d > 0).sum()),
        "A_lt_B": int((d < 0).sum()),
        "ties": int((d == 0).sum()),
    }


def statistics(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for k in sorted(df["k"].unique()):
        z = df[df["k"] == k].copy()
        for a, b in PAIRS:
            rows.append(paired_row(z, a, b, "islet", int(k)))
        mouse = z.groupby("mouse", as_index=False)[["delta", "alpha", "frc"]].mean()
        for a, b in PAIRS:
            rows.append(paired_row(mouse, a, b, "mouse", int(k)))
    return pd.DataFrame(rows)


def main() -> None:
    allk = compute_scores(drop_self=True)
    allk.to_csv(RES / "fig2_radial_all_k_islet_scores.csv", index=False, lineterminator="\n")

    stat = statistics(allk)
    stat.to_csv(RES / "fig2_radial_statistics.csv", index=False, lineterminator="\n")

    k5 = stat[(stat["level"] == "islet") & (stat["k"] == 5)].copy()
    k5.to_csv(RES / "fig2_radial_k5_summary.csv", index=False, lineterminator="\n")

    manifest = allk[allk["k"] == 5][
        ["batch", "islet", "mouse", "n_cells", "n_events", "n_delta", "n_alpha", "n_frc"]
    ].copy()
    # z-spacing is acquisition metadata (not a K-score input); keep it attached.
    zstep = pd.read_csv(FIG2 / "data" / "2D" / "z_step_um.csv")
    manifest = manifest.merge(zstep, on=["batch", "islet"], how="left", validate="one_to_one")
    manifest.to_csv(RES / "fig2_radial_sample_manifest.csv", index=False, lineterminator="\n")

    # Self-distance-kept k=5 sensitivity only (not the primary definition).
    selfk = compute_scores(drop_self=False, k_list=[5])
    selfk.to_csv(RES / "fig2_radial_self_kept_k5_scores.csv", index=False, lineterminator="\n")
    selfstat = statistics(selfk)
    selfstat.to_csv(RES / "fig2_radial_self_kept_k5_statistics.csv", index=False, lineterminator="\n")

    print("\n=== Radial all-cell K-score, k=5, islet level ===")
    print(k5[["comparison", "n", "mean_A", "mean_B", "mean_difference", "paired_p", "wilcoxon_p", "A_gt_B"]].to_string(index=False))
    print("\n=== Radial all-cell K-score, k=5, mouse level ===")
    print(stat[(stat.level == "mouse") & (stat.k == 5)][["comparison", "n", "mean_A", "mean_B", "mean_difference", "paired_p"]].to_string(index=False))
    print("\n=== Self-distance-kept sensitivity, k=5, islet level ===")
    print(selfstat[(selfstat.level == "islet") & (selfstat.k == 5)][["comparison", "n", "mean_A", "mean_B", "mean_difference", "paired_p", "A_gt_B"]].to_string(index=False))


if __name__ == "__main__":
    main()
