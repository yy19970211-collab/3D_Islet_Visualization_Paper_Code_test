r"""Figure S11A/B — automatic readouts: K-score and P_ori_auto.

Cohort: GCG 23 islets; CYN 16 islets.
These automatic readouts are exploratory / supporting; the manual P_delta in
Figure 4E/F is the primary result.

K-score   : radial-shell-matched kNN proximity score to the NPZ target cells
            (median over waves; same statistic as Figs. 2-3; k = 5).
            Group statistic = median across islets.
P_ori_auto: δ-proximal fraction — fraction of waves whose origin is
            significantly closer to the NPZ target cells than the radial-matched
            null (alpha = 0.05; k = 5).  Group statistic = median across islets.
Tests     : two-sided paired t-test (reported in Figure S11); Wilcoxon and
            mean change reported alongside.

Inputs (read-only, shared):
    Figure_4/data/4E_4F_S9_S10_S11/data/{GCG,CYN}/*.npz
    Figure_4/data/4E_4F_S9_S10_S11/data/{GCG,CYN}/manifest.csv  (z_step_um geometry)
    Figure_4/Sfigure_11/results/tables/S11_aux_per_islet.csv
        (written by fig4_aux_knn.py)
    Figure_4/data/S11_check/fig4_supp_metric_statistics.csv
        (frozen check table used for the in-script cross-check)

Outputs (flat tables in Figure_4/Sfigure_11/results/tables/):
    S11_Kscore_per_islet.csv
    S11_PoriAuto_per_islet_k5.csv
    S11_metric_statistics.csv

Run:  python Figure_4/Sfigure_11/code/fig4_supp_metric_figures.py
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import ttest_rel, wilcoxon

FIG4 = Path(__file__).resolve().parents[2]
PKG = FIG4.parent
S11 = FIG4 / "Sfigure_11"
DATA = FIG4 / "data" / "4E_4F_S9_S10_S11" / "data"
REF = FIG4 / "data" / "S11_check"
OUT_PLOT = S11 / "results" / "tables"
OUT_STAT = S11 / "results" / "tables"
OUT_PLOT.mkdir(parents=True, exist_ok=True)
OUT_STAT.mkdir(parents=True, exist_ok=True)

NBIN = 20
EPS = 1e-9
K = 5


def radial_pct(P):
    C = P - P.mean(0)
    inv = np.linalg.pinv(np.cov(C, rowvar=False))
    r = np.sqrt(np.einsum("ij,jk,ik->i", C, inv, C))
    o = np.argsort(r)
    q = np.empty(len(P))
    q[o] = np.arange(len(P)) / (len(P) - 1)
    return q


def local_kdist(P, ti, k):
    tree = cKDTree(P[ti])
    dd = tree.query(P, k=min(k + 1, len(ti)))[0]
    if dd.ndim == 1:
        dd = dd[:, None]
    mask = np.zeros(len(P), bool)
    mask[ti] = 1
    out = np.empty(len(P))
    for i, row in enumerate(dd):
        rr = row[np.isfinite(row)]
        if mask[i] and len(rr) and rr[0] < 1e-9:
            rr = rr[1:]
        rr = rr[:k]
        out[i] = rr.mean() if len(rr) else np.nan
    return out


def kscore(P, D, waves, k):
    ld = local_kdist(P, D, k)
    q = radial_pct(P)
    b = np.minimum((q * NBIN).astype(int), NBIN - 1)
    exp = np.full(NBIN, np.nan)
    for j in range(NBIN):
        z = ld[b == j]
        if len(z):
            exp[j] = np.nanmean(z)
    good = np.where(np.isfinite(exp))[0]
    exp = np.interp(np.arange(NBIN), good, exp[good])
    ws = [np.log((np.nanmean(exp[b[np.asarray(u, int)]]) + EPS) /
                 (np.nanmean(ld[np.asarray(u, int)]) + EPS)) for u in waves]
    return float(np.median(ws)) if ws else np.nan


def main():
    # ---------------- K-score per islet ----------------
    rows = []
    for coh in ["GCG", "CYN"]:
        for f in sorted((DATA / coh).glob("*.npz")):
            d = np.load(f, allow_pickle=True)
            P = d["posi"].astype(float)
            D = d["delta"].astype(int)
            rows.append(dict(cohort=coh, islet=f.stem,
                             n_10G=len(d["waves_10G"]), n_drug=len(d["waves_drug"]),
                             K_10G=kscore(P, D, d["waves_10G"], K),
                             K_drug=kscore(P, D, d["waves_drug"], K)))
    kdf = pd.DataFrame(rows)
    kdf["K_change"] = kdf.K_drug - kdf.K_10G
    # Carry the measured per-islet z-step alongside the automatic readout.
    geo = []
    for coh in ["GCG", "CYN"]:
        mf = pd.read_csv(DATA / coh / "manifest.csv")[["islet", "z_step_um"]]
        geo.append(mf.assign(cohort=coh))
    kdf = kdf.merge(pd.concat(geo, ignore_index=True), on=["cohort", "islet"],
                    how="left", validate="one_to_one")
    if kdf["z_step_um"].isna().any():
        raise SystemExit("ERROR: missing z_step_um for an S11 islet")
    kdf.to_csv(OUT_PLOT / "S11_Kscore_per_islet.csv", index=False, lineterminator="\n")

    # cross-check against the frozen canonical K-score table (if supplied)
    ref_k_path = REF / "fig4_supp_Kscore_islet.csv"
    if ref_k_path.exists():
        ref_k = pd.read_csv(ref_k_path)
        chk = kdf.merge(ref_k, on=["cohort", "islet"], suffixes=("_new", "_can"), how="outer")
        diff = max(float((chk.K_10G_new - chk.K_10G_can).abs().max()),
                   float((chk.K_drug_new - chk.K_drug_can).abs().max()))
        print("cross-check K-score vs canonical: rows %d/%d, max abs diff %.3g" % (
            len(kdf), len(ref_k), diff))
        if len(chk) != len(kdf) or diff > 1e-12:
            raise SystemExit("ERROR: K-score does not reproduce the canonical table")
    else:
        print("no frozen K-score reference found at %s; skipping content cross-check" % ref_k_path)

    # ---------------- P_ori_auto (k = 5) ----------------
    aux_path = OUT_PLOT / "S11_aux_per_islet.csv"
    if not aux_path.exists():
        raise SystemExit("ERROR: S11_aux_per_islet.csv not found; run fig4_aux_knn.py first")
    aux = pd.read_csv(aux_path)
    p5 = aux[aux.k == K][["cohort", "islet", "P10G", "Pdrug", "change"]].rename(
        columns={"P10G": "Pori_10G", "Pdrug": "Pori_drug", "change": "Pori_change"})
    p5 = p5.sort_values(["cohort", "islet"]).reset_index(drop=True)
    p5.to_csv(OUT_PLOT / "S11_PoriAuto_per_islet_k5.csv", index=False, lineterminator="\n")
    m = kdf.merge(p5, on=["cohort", "islet"], how="inner")

    # ---------------- statistics ----------------
    st = []
    for coh in ["GCG", "CYN"]:
        v = m[m.cohort == coh]
        for metric, label in [("K", "K-score"), ("Pori", "P_ori_auto")]:
            x = v[f"{metric}_10G"].to_numpy(float)
            y = v[f"{metric}_drug"].to_numpy(float)
            t = ttest_rel(y, x)
            w = wilcoxon(y, x)
            st.append(dict(cohort=coh, n=len(v), metric=label,
                           median_10G=np.median(x), median_drug=np.median(y),
                           median_change=np.median(y - x),
                           mean_10G=x.mean(), mean_drug=y.mean(), mean_change=(y - x).mean(),
                           up=int((y > x).sum()), down=int((y < x).sum()),
                           paired_t=t.statistic, paired_p=t.pvalue, wilcoxon_p=w.pvalue))
    st = pd.DataFrame(st)
    st.to_csv(OUT_STAT / "S11_metric_statistics.csv", index=False, lineterminator="\n")

    # cross-check against the frozen canonical metric statistics
    ref_m_path = REF / "fig4_supp_metric_statistics.csv"
    if ref_m_path.exists():
        ref_m = pd.read_csv(ref_m_path)
        chk = st.merge(ref_m, on=["cohort", "metric"], suffixes=("_new", "_can"))
        diff = max(float((chk.median_10G_new - chk.median_10G_can).abs().max()),
                   float((chk.paired_p_new - chk.paired_p_can).abs().max()))
        print("cross-check metric statistics vs canonical: max abs diff %.3g" % diff)
        if len(chk) != len(st) or diff > 1e-9:
            raise SystemExit("ERROR: metric statistics do not reproduce the canonical table")
    else:
        print("no frozen metric-statistics reference found at %s; skipping content cross-check" % ref_m_path)

    print(st.to_string(index=False))
    print("wrote S11_Kscore_per_islet.csv, S11_PoriAuto_per_islet_k5.csv, S11_metric_statistics.csv")


if __name__ == "__main__":
    main()
