"""Fig.S7B - manual annotation vs automated wave-origin metric.

Manual ground truth : manual_labels/source/Figure_3/laser_ablation_original.xlsx
                      `10G delta`      = fraction of pre-ablation waves starting at
                                         the manually identified delta site
                      `Ablation delta` = same after ablation
Automated           : Sfigure_7/work/fig3_knn_islet_scores.csv,
                      k = 5 (radial-matched kNN)

Intermediate output: Sfigure_7/work/fig3_manual_vs_auto.csv (+ console summary).
The final per-islet table is Sfigure_7/results/tables/S7B_manual_vs_auto_per_islet.csv.

Paths are resolved from this file, so the script can be run from anywhere::

    python Figure_3/Sfigure_7/code/fig3_manual_vs_auto.py
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd
from scipy.stats import pearsonr, spearmanr, ttest_rel, wilcoxon

FIG_ROOT = Path(__file__).resolve().parents[2]
S7 = FIG_ROOT / "Sfigure_7"
WORK = S7 / "work"
RES = WORK
MANUAL_XLSX = (FIG_ROOT.parent / "manual_labels" / "source" / "Figure_3"
               / "laser_ablation_original.xlsx")

K = 5


def main():
    RES.mkdir(parents=True, exist_ok=True)
    manual = pd.read_excel(MANUAL_XLSX, sheet_name="Sheet1")
    man = (manual[["Islet ID", "10G delta", "Ablation delta"]]
           .rename(columns={"Islet ID": "islet", "10G delta": "man_pre", "Ablation delta": "man_post"})
           .dropna(subset=["islet"]))

    knn = pd.read_csv(RES / "fig3_knn_islet_scores.csv")
    knn = (knn[knn.k == K][["islet", "score_pre", "score_post"]]
           .rename(columns={"score_pre": "knn_pre", "score_post": "knn_post"}))

    df = man.merge(knn, on="islet", how="inner").sort_values("islet")
    df["man_drop"] = df.man_pre - df.man_post
    df["knn_drop"] = df.knn_pre - df.knn_post
    df.to_csv(RES / "fig3_manual_vs_auto.csv", index=False, lineterminator="\n")
    print(df.to_string(index=False))

    m = df.dropna(subset=["man_pre", "man_post"])
    print(f"\nmanual primary: n={len(m)}  pre={m.man_pre.mean():.3f}  post={m.man_post.mean():.3f}  "
          f"change={(m.man_post - m.man_pre).mean():+.3f}  "
          f"paired-t p={ttest_rel(m.man_post, m.man_pre)[1]:.3g}  "
          f"wilcoxon p={wilcoxon(m.man_post, m.man_pre)[1]:.3g}  "
          f"down={int((m.man_post < m.man_pre).sum())}/{len(m)}")

    print("\nmanual vs automated:")
    for label, a, b in [("manual_pre  vs knn_pre", "man_pre", "knn_pre"),
                        ("manual_post vs knn_post", "man_post", "knn_post"),
                        ("manual_drop vs knn_drop", "man_drop", "knn_drop")]:
        v = df.dropna(subset=[a, b])
        r, p = pearsonr(v[a], v[b])
        rho, p_rho = spearmanr(v[a], v[b])
        print(f"  {label}  n={len(v):2d}  pearson r={r:+.3f} (p={p:.3f})  spearman={rho:+.3f} (p={p_rho:.3f})")

    print(f"\nwrote {RES / 'fig3_manual_vs_auto.csv'}")


if __name__ == "__main__":
    main()
