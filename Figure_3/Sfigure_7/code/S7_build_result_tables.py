"""Build the authoritative result tables for Figure S7.

Figure S7 has two panels:
  S7A  per-islet WIS before/after panels (18 panels, 4x5 grid; shared
       manual-scoring notebook)
  S7B  K-score (radial-shell-matched kNN proximity of wave origins to the
       ablated delta cells; k=5) before vs after ablation, 18 islets

Canonical inputs
  manual_labels/source/Figure_3/manual_scoring_detail.nb
  manual_labels/derived/ablation_reanalysis_source.csv
  manual_labels/source/Figure_3/laser_ablation_original.xlsx
  Sfigure_7 work intermediates: fig3_knn_islet_scores.csv, fig3_knn_statistics.csv,
  fig3_manual_vs_auto.csv, fig3_removed_slow_oscillations.csv
  Sfigure_7/data/machine/data/<Islet>/*_rlt.mat (row-count accounting)

Outputs
  results/tables/S7A_WIS_complete_panels.csv
  results/tables/S7A_panel_to_islet.csv
  results/tables/S7B_knn_islet_scores_all_k.csv
  results/tables/S7B_knn_islet_scores_k5.csv
  results/tables/S7B_manual_vs_auto_per_islet.csv
  results/tables/S7B_knn_statistics.csv
  results/tables/S7B_knn_mouse_level_per_mouse.csv
  results/tables/S7B_knn_mouse_level_summary.csv
  results/tables/S7B_manual_primary_paired_test.csv
  results/tables/S7B_manual_vs_auto_correlations.csv
  results/tables/S7B_wave_counts_manual_vs_auto.csv
  results/tables/S7_QC_removed_slow_oscillations.csv
  results/tables/S7_QC_slow_oscillation_summary.csv
  results/tables/S7_QC_wave_accounting.csv

The script needs numpy, pandas, scipy and openpyxl only (no matplotlib).
Run from anywhere:
    python Sfigure_7/code/S7_build_result_tables.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
from scipy.io import loadmat
from scipy.stats import pearsonr, spearmanr, t as tdist, ttest_rel, wilcoxon

COHORT = [
    "Islet_1_1", "Islet_2_6", "Islet_3_1", "Islet_3_2", "Islet_3_3",
    "Islet_4_1", "Islet_4_2", "Islet_5_1", "Islet_5_2", "Islet_6_1",
    "Islet_6_2", "Islet_7_2", "Islet_10_1", "Islet_10_2", "Islet_10_4",
    "Islet_11_1", "Islet_12_1", "Islet_12_2",
]
K_LIST = [1, 3, 5, 10, 30]
K_PRIMARY = 5


FIG_ROOT = Path(__file__).resolve().parents[2]
SIMPLIFIED = FIG_ROOT.parent
S7 = FIG_ROOT / "Sfigure_7"
MACHINE = S7 / "data" / "machine"
WORK = S7 / "work"
TABLES = S7 / "results" / "tables"
PLOT = TABLES
STATS = TABLES
PLOT.mkdir(parents=True, exist_ok=True)
STATS.mkdir(parents=True, exist_ok=True)

MANUAL_SOURCE = SIMPLIFIED / "manual_labels" / "source" / "Figure_3"
MANUAL_DERIVED = SIMPLIFIED / "manual_labels" / "derived"
SOURCE_CSV = MANUAL_DERIVED / "ablation_reanalysis_source.csv"
SCORING_NB = MANUAL_SOURCE / "manual_scoring_detail.nb"
MANUAL_XLSX = MANUAL_SOURCE / "laser_ablation_original.xlsx"

sys.path.insert(0, str(FIG_ROOT / "code"))
from fig3_notebook import parse_notebook  # noqa: E402


def mouse_of(islet: str) -> str:
    """Mouse label inferred from the islet ID (Islet_<mouse>_<islet>)."""
    return "M" + islet.split("_")[1]


def write_csv(df: pd.DataFrame, path: Path) -> None:
    df.to_csv(path, index=False, lineterminator="\n")
    print(f"wrote {path.relative_to(FIG_ROOT)}  ({len(df)} rows)")


def paired_stats(x, y, label: str, note: str = "") -> dict:
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    d = y - x
    n = len(d)
    sd = d.std(ddof=1)
    ci = tdist.interval(0.95, n - 1, loc=d.mean(), scale=sd / np.sqrt(n))
    tt = ttest_rel(y, x)
    wx = wilcoxon(y, x)
    up, down, tie = int((d > 0).sum()), int((d < 0).sum()), int((d == 0).sum())
    return {
        "analysis": label,
        "n": n,
        "before_mean": float(x.mean()),
        "before_median": float(np.median(x)),
        "after_mean": float(y.mean()),
        "after_median": float(np.median(y)),
        "mean_change_after_minus_before": float(d.mean()),
        "ci95_low": float(ci[0]),
        "ci95_high": float(ci[1]),
        "paired_t": float(tt.statistic),
        "paired_p": float(tt.pvalue),
        "cohen_dz": float(d.mean() / sd),
        "wilcoxon_p": float(wx.pvalue),
        "n_increase": up,
        "n_decrease": down,
        "n_tie": tie,
        "note": note,
    }


# --------------------------------------------------------------------------- S7A
def build_s7a() -> None:
    """Per-islet WIS panel table (18 panels) and panel -> islet mapping."""
    src = pd.read_csv(SOURCE_CSV)
    if list(src["islet"]) != COHORT or len(src) != 18:
        raise ValueError("source table is not the 18-islet cohort in order")
    parsed = parse_notebook(src, SCORING_NB)
    tgt = src.set_index("islet")
    rows, mapping = [], []
    for idx, islet in enumerate(src["islet"]):
        p = parsed[islet]
        pb, pa = p["before"], p["after"]
        sites = sorted(set(pb) | set(pa))
        ts = [int(x) for x in str(tgt.loc[islet, "target_set"]).split("+")]
        for s in sites:
            rows.append({
                "panel": idx + 1,
                "islet": islet,
                "site": s,
                "before_fraction": float(pb.get(s, 0.0)),
                "after_fraction": float(pa.get(s, 0.0)),
                "is_target": s in ts,
            })
        mapping.append({
            "panel": idx + 1,
            "islet": islet,
            "target_sites": "+".join(str(t) for t in ts),
            "n_before": int(tgt.loc[islet, "n_before"]),
            "n_after": int(tgt.loc[islet, "n_after"]),
            "observed_sites": ",".join(str(s) for s in sites),
            "newly_emerged_sites": ",".join(str(s) for s in sorted(set(pa) - set(pb))),
        })
    write_csv(pd.DataFrame(rows), PLOT / "S7A_WIS_complete_panels.csv")
    write_csv(pd.DataFrame(mapping), PLOT / "S7A_panel_to_islet.csv")


# --------------------------------------------------------------------------- S7B
def build_s7b() -> None:
    knn = pd.read_csv(WORK / "fig3_knn_islet_scores.csv")
    knn["mouse"] = knn["islet"].map(mouse_of)
    if sorted(knn["k"].unique().tolist()) != K_LIST:
        raise ValueError(f"unexpected k values: {sorted(knn['k'].unique().tolist())}")
    if knn["islet"].nunique() != 18 or set(knn["islet"]) != set(COHORT):
        raise ValueError("kNN score table does not contain exactly the 18-islet cohort")
    if len(knn) != 18 * len(K_LIST):
        raise ValueError(f"expected 90 islet x k rows, found {len(knn)}")

    write_csv(knn[["islet", "mouse", "k", "n_cells", "n_killed", "n_waves_pre", "n_waves_post",
                   "score_pre", "score_post", "delta"]],
              PLOT / "S7B_knn_islet_scores_all_k.csv")

    k5 = knn[knn.k == K_PRIMARY].copy().sort_values("islet")
    k5_plot = k5[["islet", "mouse", "n_cells", "n_killed", "n_waves_pre", "n_waves_post",
                  "score_pre", "score_post", "delta"]].rename(columns={"delta": "change"})
    write_csv(k5_plot, PLOT / "S7B_knn_islet_scores_k5.csv")

    stats_rows = []
    for k in K_LIST:
        d = knn[knn.k == k]
        pre = d.score_pre.to_numpy(float)
        post = d.score_post.to_numpy(float)
        stats_rows.append({
            "k": k,
            "n": len(d),
            "mean_pre": float(pre.mean()),
            "mean_post": float(post.mean()),
            "mean_change": float((post - pre).mean()),
            "p_ttest": float(ttest_rel(post, pre).pvalue),
            "p_wilcoxon": float(wilcoxon(post, pre).pvalue),
            "down": int((post < pre).sum()),
        })
    stats = pd.DataFrame(stats_rows)
    archived = pd.read_csv(WORK / "fig3_knn_statistics.csv")
    merged = stats.merge(archived, on="k", suffixes=("_new", "_old"))
    for col in ["mean_pre", "mean_post", "mean_change", "p_ttest", "p_wilcoxon"]:
        if not np.allclose(merged[f"{col}_new"], merged[f"{col}_old"], rtol=1e-10, atol=1e-12):
            raise ValueError(f"kNN statistics differ from archived table in {col}")
    write_csv(stats, STATS / "S7B_knn_statistics.csv")

    # mouse-level sensitivity (mouse inferred from the islet ID prefix; 10 mice)
    m = k5.groupby("mouse", sort=False).agg(
        n_islets=("islet", "size"),
        score_pre=("score_pre", "mean"),
        score_post=("score_post", "mean"),
    ).reset_index()
    m["change"] = m["score_post"] - m["score_pre"]
    m = m.sort_values("mouse", key=lambda s: s.str[1:].astype(int)).reset_index(drop=True)
    write_csv(m, STATS / "S7B_knn_mouse_level_per_mouse.csv")
    mouse_test = paired_stats(
        m.score_pre, m.score_post, "K_score_k5_mouse_level",
        "Mouse-level sensitivity; mouse inferred from the first index of the islet ID "
        "(10 mice; no explicit animal table is archived).")
    write_csv(pd.DataFrame([mouse_test]), STATS / "S7B_knn_mouse_level_summary.csv")

    # manual-vs-automated concordance (per-islet table shipped with the pipeline)
    man = pd.read_csv(WORK / "fig3_manual_vs_auto.csv")
    if len(man) != 18 or set(man["islet"]) != set(COHORT):
        raise ValueError("manual-vs-auto table does not contain exactly the 18-islet cohort")
    man = man.copy()
    man["mouse"] = man["islet"].map(mouse_of)
    write_csv(man[["islet", "mouse", "man_pre", "man_post", "knn_pre", "knn_post",
                   "man_drop", "knn_drop"]], PLOT / "S7B_manual_vs_auto_per_islet.csv")

    rows = []
    for label, a, b in [("manual_pre vs knn_pre", "man_pre", "knn_pre"),
                        ("manual_post vs knn_post", "man_post", "knn_post"),
                        ("manual_drop vs knn_drop", "man_drop", "knn_drop")]:
        v = man.dropna(subset=[a, b])
        r, p = pearsonr(v[a], v[b])
        rho, p_rho = spearmanr(v[a], v[b])
        rows.append({"comparison": label, "n": len(v),
                     "pearson_r": float(r), "pearson_p": float(p),
                     "spearman_rho": float(rho), "spearman_p": float(p_rho)})
    write_csv(pd.DataFrame(rows), STATS / "S7B_manual_vs_auto_correlations.csv")

    # manual primary result from the manual summary xlsx (rounded to 2-3 decimals;
    # the canonical notebook-derived 3C values are in Figure_3/result).
    wb = openpyxl.load_workbook(MANUAL_XLSX, data_only=True)["Sheet1"]
    manual = pd.DataFrame(
        [(r[0], r[1], r[3]) for r in wb.iter_rows(min_row=2, values_only=True) if r[0]],
        columns=["islet", "man_pre", "man_post"])
    if list(manual["islet"]) != COHORT:
        raise ValueError("manual summary xlsx does not contain exactly the 18-islet cohort")
    man_primary = paired_stats(
        manual.man_pre, manual.man_post, "manual_xlsx_targeted_site",
        "Manual summary table (manual_labels/source/Figure_3/laser_ablation_original.xlsx; "
        "values rounded to 2-3 decimals). "
        "The canonical notebook-derived 3C test in Figure_3/results/tables uses full-precision fractions "
        "(before mean 0.509 -> after mean 0.045, paired-t p=3.58e-07, 18/18 down).")
    man_primary["n_down"] = man_primary.pop("n_decrease")
    man_primary["n_up"] = man_primary.pop("n_increase")
    write_csv(pd.DataFrame([man_primary]), STATS / "S7B_manual_primary_paired_test.csv")

    # manual vs automated wave-count accounting (per islet)
    src = pd.read_csv(SOURCE_CSV)
    wc = src[["islet", "n_before", "n_after"]].merge(
        k5[["islet", "n_waves_pre", "n_waves_post"]], on="islet", how="left")
    wc["manual_n_before"] = wc.pop("n_before")
    wc["manual_n_after"] = wc.pop("n_after")
    wc["auto_n_waves_pre"] = wc.pop("n_waves_pre")
    wc["auto_n_waves_post"] = wc.pop("n_waves_post")
    wc["diff_pre_auto_minus_manual"] = wc.auto_n_waves_pre - wc.manual_n_before
    wc["diff_post_auto_minus_manual"] = wc.auto_n_waves_post - wc.manual_n_after
    wc["same_count_pre"] = wc.manual_n_before == wc.auto_n_waves_pre
    wc["same_count_post"] = wc.manual_n_after == wc.auto_n_waves_post
    write_csv(wc, STATS / "S7B_wave_counts_manual_vs_auto.csv")

    # ---- slow-oscillation QC ----
    slow = pd.read_csv(WORK / "fig3_removed_slow_oscillations.csv")
    if len(slow) != 109:
        raise ValueError(f"expected 109 removed slow-oscillation records, found {len(slow)}")
    slow_out = slow.rename(columns={"osc": "oscillation_index"}).copy()
    write_csv(slow_out, STATS / "S7_QC_removed_slow_oscillations.csv")

    sl_rows = []
    for phase in ("10G", "abla"):
        d = slow[slow.phase == phase]
        sl_rows.append({"phase": phase, "n_removed": len(d), "n_islets_affected": d.islet.nunique()})
    sl_rows.append({"phase": "total", "n_removed": len(slow), "n_islets_affected": slow.islet.nunique()})
    write_csv(pd.DataFrame(sl_rows), STATS / "S7_QC_slow_oscillation_summary.csv")

    fast_pre = int(src.merge(k5[["islet", "n_waves_pre"]], on="islet").n_waves_pre.sum())
    fast_post = int(src.merge(k5[["islet", "n_waves_post"]], on="islet").n_waves_post.sum())
    rlt_files = sorted((MACHINE / "data").rglob("*_rlt.mat"))
    annotated_total = int(sum(loadmat(p)["Expression1"].shape[0] for p in rlt_files))
    if annotated_total != 1568:
        raise ValueError(f"expected 1568 annotated S7 rlt rows, found {annotated_total}")
    no_wave = annotated_total - (fast_pre + fast_post) - len(slow)
    if no_wave != 86:
        raise ValueError(f"expected 86 annotated-but-no-wave S7 records, found {no_wave}")
    acc = pd.DataFrame([
        {"metric": "annotated_oscillations_total", "value": annotated_total,
         "note": "Row count over the 36 canonical S7 machine rlt files (18 islets x 2 phases); "
                 "slow and no-wave records are both stored as empty records."},
        {"metric": "slow_oscillations_removed", "value": int(len(slow)),
         "note": "Manual slow-oscillation flags (slowse10G1 / slowse10Gabla); 10G 47, abla 62."},
        {"metric": "fast_waves_detected", "value": fast_pre + fast_post,
         "note": f"Non-empty slow-oscillation-free origin records in 10G_*_rlt.mat: 10G {fast_pre}, abla {fast_post}."},
        {"metric": "annotated_oscillations_without_detected_wave", "value": no_wave,
         "note": "Remainder of the 36-rlt row total after slow records and detected fast waves (86); "
                 "both slow and no-wave records are empty in the archived rlt files."},
        {"metric": "manual_scored_waves", "value": int(src.n_before.sum() + src.n_after.sum()),
         "note": "18-islet manual scoring notebook: pre 788 (sum of n_before) + post 616 (sum of n_after)."},
        {"metric": "manual_vs_auto_same_wave_count_pre_islets", "value": int(wc.same_count_pre.sum()),
         "note": "Number of islets (of 18) where manual n_before equals automated non-empty wave count."},
        {"metric": "manual_vs_auto_same_wave_count_post_islets", "value": int(wc.same_count_post.sum()),
         "note": "Number of islets (of 18) where manual n_after equals automated non-empty wave count."},
    ])
    write_csv(acc, STATS / "S7_QC_wave_accounting.csv")

    print("\n--- S7B K-score (k=5) ---")
    print(k5_plot[["islet", "score_pre", "score_post", "change"]].round(4).to_string(index=False))
    print("\n--- S7B statistics (k sweep) ---")
    print(stats.round(5).to_string(index=False))
    print("\n--- mouse-level (k=5) ---")
    print(pd.DataFrame([mouse_test])[["n", "before_mean", "after_mean", "paired_p", "wilcoxon_p",
                                      "n_increase", "n_decrease"]].round(4).to_string(index=False))
    print("\n--- manual vs automated correlations ---")
    print(pd.DataFrame(rows).round(4).to_string(index=False))
    print("\n--- manual primary (summary xlsx, rounded) ---")
    print(pd.DataFrame([man_primary])[["n", "before_mean", "after_mean", "paired_p", "wilcoxon_p",
                                       "n_down"]].round(4).to_string(index=False))


def main() -> None:
    build_s7a()
    build_s7b()
    print("\nDone: Figure S7 result tables written to Sfigure_7/results/tables.")


if __name__ == "__main__":
    main()
