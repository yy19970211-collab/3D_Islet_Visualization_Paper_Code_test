r"""Figure S11B — automatic auxiliary δ-proximal labeling (P_ori_auto).

Cohort: GCG 23 islets; CYN 16 islets.
The manual P_delta (Figure 4E/F) is the PRIMARY result; this automatic readout is
supporting / exploratory evidence.

Target: the NPZ ``delta`` array holds 0-based indices of the target cells in
``posi`` (39 islets).

Per-wave p < 0.05 decision (no score or radius cutoff): a wave is **δ-proximal**
if its wave-initiation (WI) cluster is *significantly* closer to δ cells than
radial-matched chance.

Metric (same kNN statistic as Fig.2/Fig.3, target = tdTomato δ cells), per wave:
    local[i] = mean distance from cell i to its k nearest tdTomato δ cells
    obs      = mean(local[WI cluster])
    null     = mean(local[|S| cells drawn from the SAME radial shell as the WI cells])
               (Mahalanobis radial percentile, NBIN=20; B draws)
    p        = (1 + #{null <= obs}) / (B + 1)
    δ-proximal if p < ALPHA (ALPHA = 0.05; no score cutoff, no radius threshold)
P_ori_auto = fraction of δ-proximal waves; compared 10G -> drug, paired across
islets.  k is swept over 1, 3, 5, 10, 30; seeds are stable (zlib.crc32).

Inputs (read-only, shared):
    Figure_4/data/4E_4F_S9_S10_S11/data/{GCG,CYN}/*.npz
    manual_labels/derived/{GCG_manual.csv, CYN_manual.csv}

Outputs (flat tables in Figure_4/Sfigure_11/results/tables/):
    S11_aux_per_islet.csv
    S11_manual_vs_auto_per_islet.csv
    S11_aux_k_sensitivity_statistics.csv
    S11_aux_alpha_sensitivity.csv

Run:  python Figure_4/Sfigure_11/code/fig4_aux_knn.py
"""
from __future__ import annotations

import zlib
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import pearsonr, ttest_rel

K_LIST = [1, 3, 5, 10, 30]
NBIN = 20
B = 1000
ALPHA = 0.05
SEED = 20260910

FIG4 = Path(__file__).resolve().parents[2]
PKG = FIG4.parent
S11 = FIG4 / "Sfigure_11"
DATA = FIG4 / "data" / "4E_4F_S9_S10_S11" / "data"
MAN = PKG / "manual_labels" / "derived"
OUT_PLOT = S11 / "results" / "tables"
OUT_STAT = S11 / "results" / "tables"
OUT_PLOT.mkdir(parents=True, exist_ok=True)
OUT_STAT.mkdir(parents=True, exist_ok=True)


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


def wave_pvalues(P, D, waves, k, rng):
    ld = local_kdist(P, D, k)
    q = radial_pct(P)
    b = np.minimum((q * NBIN).astype(int), NBIN - 1)
    bins = [np.where(b == j)[0] for j in range(NBIN)]
    out = []
    for S in waves:
        S = np.asarray(S, dtype=int)
        if S.size == 0:
            continue
        obs = np.nanmean(ld[S])
        bs = b[S]
        draws = []
        for j in range(NBIN):
            nj = int((bs == j).sum())
            if nj > 0:
                draws.append(rng.choice(bins[j], size=(B, nj), replace=True))
        M = np.concatenate(draws, axis=1)
        null = np.nanmean(ld[M], axis=1)
        out.append((1 + np.sum(null <= obs)) / (B + 1))
    return np.array(out)


def pdelta(P, D, waves, k, rng):
    p = wave_pvalues(P, D, waves, k, rng)
    return float((p < ALPHA).mean()) if p.size else np.nan


def main():
    rows = []
    k5_cache = {}
    for coh in ["GCG", "CYN"]:
        for f in sorted((DATA / coh).glob("*.npz")):
            d = np.load(f, allow_pickle=True)
            P = d["posi"].astype(float)
            D = d["delta"].astype(int)
            for k in K_LIST:
                rng = np.random.default_rng(SEED + zlib.crc32(f"{coh}/{f.stem}/{k}".encode()))
                pv10 = wave_pvalues(P, D, d["waves_10G"], k, rng)
                pvdr = wave_pvalues(P, D, d["waves_drug"], k, rng)
                p10 = float((pv10 < ALPHA).mean()) if pv10.size else np.nan
                pdr = float((pvdr < ALPHA).mean()) if pvdr.size else np.nan
                rows.append(dict(cohort=coh, islet=f.stem, k=k,
                                 n_10G=len(d["waves_10G"]), n_drug=len(d["waves_drug"]),
                                 P10G=p10, Pdrug=pdr))
                if k == 5:
                    k5_cache[(coh, f.stem)] = (pv10, pvdr)
    res = pd.DataFrame(rows)
    res["change"] = res.Pdrug - res.P10G
    res.to_csv(OUT_PLOT / "S11_aux_per_islet.csv", index=False, lineterminator="\n")

    man = pd.concat([pd.read_csv(MAN / "GCG_manual.csv").assign(cohort="GCG"),
                     pd.read_csv(MAN / "CYN_manual.csv").assign(cohort="CYN")])
    st = []
    for coh in ["GCG", "CYN"]:
        m = man[man.cohort == coh][["islet", "mouse"]]
        for k in K_LIST:
            z = res[(res.cohort == coh) & (res.k == k)].merge(m, on="islet", how="left")
            mo = z.groupby("mouse", as_index=False)[["P10G", "Pdrug"]].mean()
            tm = ttest_rel(mo.Pdrug, mo.P10G) if len(mo) > 1 else None
            st.append(dict(cohort=coh, k=k, n_islet=len(z),
                           mean_10G=z.P10G.mean(), mean_drug=z.Pdrug.mean(),
                           change=z.change.mean(), up=int((z.change > 0).sum()),
                           p_islet=ttest_rel(z.Pdrug, z.P10G).pvalue,
                           n_mouse=len(mo), mouse_change=(mo.Pdrug - mo.P10G).mean(),
                           mouse_up=int(((mo.Pdrug - mo.P10G) > 0).sum()),
                           p_mouse=(tm.pvalue if tm else np.nan)))
    stat = pd.DataFrame(st)
    stat.to_csv(OUT_STAT / "S11_aux_k_sensitivity_statistics.csv", index=False, lineterminator="\n")

    k5 = res[res.k == 5].merge(man, on=["islet", "cohort"], how="inner").rename(
        columns={"10G_delta_fraction": "man_10G", "drug_delta_fraction": "man_drug",
                 "P10G": "auto_10G", "Pdrug": "auto_drug"})
    k5["man_change"] = k5.man_drug - k5.man_10G
    k5["auto_change"] = k5.auto_drug - k5.auto_10G
    k5[["cohort", "islet", "fig4_id", "mouse", "man_10G", "man_drug", "man_change",
        "auto_10G", "auto_drug", "auto_change"]].sort_values(
        ["cohort", "islet"]).to_csv(OUT_PLOT / "S11_manual_vs_auto_per_islet.csv",
                                    index=False, lineterminator="\n")

    # alpha sensitivity (k = 5); reuse the cached k=5 per-wave p-values
    asens = []
    for coh in ["GCG", "CYN"]:
        P10, PDR = {}, {}
        for f in sorted((DATA / coh).glob("*.npz")):
            P10[f.stem], PDR[f.stem] = k5_cache[(coh, f.stem)]
        for al in [0.10, 0.05, 0.02, 0.01, 0.005]:
            a = np.array([(P10[i] < al).mean() for i in P10])
            b = np.array([(PDR[i] < al).mean() for i in PDR])
            asens.append(dict(cohort=coh, alpha=al, mean_10G=a.mean(), mean_drug=b.mean(),
                              change=(b - a).mean(), p_islet=ttest_rel(b, a).pvalue,
                              up=int((b > a).sum())))
    pd.DataFrame(asens).to_csv(OUT_STAT / "S11_aux_alpha_sensitivity.csv",
                               index=False, lineterminator="\n")

    pd.set_option("display.width", 200, "display.float_format", lambda x: "%.3f" % x)
    print(stat.to_string(index=False))
    print("\n-- manual vs auto (k=5) --")
    for coh in ["GCG", "CYN"]:
        v = k5[k5.cohort == coh]
        print("  %s n=%d level r=%.3f (p=%.3f) change r=%.3f (p=%.3f)" % (
            coh, len(v), *pearsonr(v.auto_10G, v.man_10G), *pearsonr(v.auto_change, v.man_change)))
    print("\nwrote S11_aux_per_islet.csv, S11_manual_vs_auto_per_islet.csv, "
          "S11_aux_k_sensitivity_statistics.csv, S11_aux_alpha_sensitivity.csv")


if __name__ == "__main__":
    main()
