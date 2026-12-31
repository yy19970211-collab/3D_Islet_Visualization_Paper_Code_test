r"""Figure S11 — direction concordance between manual, automatic and K-score readouts.

Merges the per-islet manual P_delta, automatic P_ori_auto (k=5) and K-score
(k=5) tables written by fig4_aux_knn.py and fig4_supp_metric_figures.py.

Outputs (flat tables in Figure_4/Sfigure_11/results/tables/):
    S11_direction_concordance_by_islet.csv
    S11_direction_summary.csv

Key observation for CYN:
    manual (+7.2 pp mean) and automatic (+2.9 pp mean) point in the same
    direction, but K-score goes the opposite way (median 0.346 -> 0.302,
    6 up / 10 down; manual vs K concordant only 7/16 islets).

Run:  python Figure_4/Sfigure_11/code/S11_direction_summary.py
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

FIG4 = Path(__file__).resolve().parents[2]
S11 = FIG4 / "Sfigure_11"
OUT_PLOT = S11 / "results" / "tables"
OUT_STAT = S11 / "results" / "tables"
OUT_PLOT.mkdir(parents=True, exist_ok=True)
OUT_STAT.mkdir(parents=True, exist_ok=True)


def concord(a, b):
    c = int(((a > 0) & (b > 0)).sum() + ((a < 0) & (b < 0)).sum())
    d = int(((a > 0) & (b < 0)).sum() + ((a < 0) & (b > 0)).sum())
    ties = len(a) - c - d
    return c, d, ties


def main():
    mv = pd.read_csv(OUT_PLOT / "S11_manual_vs_auto_per_islet.csv")
    ks = pd.read_csv(OUT_PLOT / "S11_Kscore_per_islet.csv")
    df = mv.merge(ks[["cohort", "islet", "K_10G", "K_drug", "K_change"]],
                  on=["cohort", "islet"], how="inner")
    if len(df) != 39:
        raise SystemExit(f"ERROR: expected 39 islet rows, found {len(df)}")
    df["manual_change"] = df.man_change
    df["auto_change"] = df.auto_change
    df["tie_manual_auto"] = (df.manual_change == 0) | (df.auto_change == 0)
    df.to_csv(OUT_PLOT / "S11_direction_concordance_by_islet.csv",
              index=False, lineterminator="\n")

    rows = []
    for coh in ("GCG", "CYN"):
        v = df[df.cohort == coh]
        m = v.manual_change.to_numpy(float)
        a = v.auto_change.to_numpy(float)
        k = v.K_change.to_numpy(float)
        for name, x, y in (("manual-auto", m, a), ("manual-K", m, k), ("auto-K", a, k)):
            r, p = stats.pearsonr(x, y)
            c, d, t = concord(x, y)
            rows.append(dict(cohort=coh, kind="change_correlation", pair=name, n=len(v),
                             pearson_r=float(r), pearson_p=float(p),
                             concordant=c, discordant=d, ties=t,
                             spearman_rho=np.nan, spearman_p=np.nan))
        for name, base, ch in (("manual", v.man_10G.to_numpy(float), m),
                               ("auto", v.auto_10G.to_numpy(float), a),
                               ("K", v.K_10G.to_numpy(float), k)):
            r, p = stats.pearsonr(base, ch)
            rho, sp = stats.spearmanr(base, ch)
            rows.append(dict(cohort=coh, kind="baseline_vs_change", pair=name, n=len(v),
                             pearson_r=float(r), pearson_p=float(p),
                             concordant=np.nan, discordant=np.nan, ties=np.nan,
                             spearman_rho=float(rho), spearman_p=float(sp)))
    out = pd.DataFrame(rows)
    out.to_csv(OUT_STAT / "S11_direction_summary.csv", index=False, lineterminator="\n")

    print("Direction summary:")
    for r in out.itertuples():
        if r.kind == "change_correlation":
            print(f"  {r.cohort:3s} {r.pair:11s}: r={r.pearson_r:+.3f} p={r.pearson_p:.3f}; "
                  f"concordant/discordant/ties = {int(r.concordant)}/{int(r.discordant)}/{int(r.ties)}")
        else:
            print(f"  {r.cohort:3s} baseline~change {r.pair:6s}: r={r.pearson_r:+.3f} "
                  f"p={r.pearson_p:.3f}, rho={r.spearman_rho:+.3f} p={r.spearman_p:.3f}")
    print("Wrote S11_direction_concordance_by_islet.csv and S11_direction_summary.csv.")


if __name__ == "__main__":
    main()
