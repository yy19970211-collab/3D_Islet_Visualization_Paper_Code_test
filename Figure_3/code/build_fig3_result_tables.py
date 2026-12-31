"""Build the authoritative result tables for Figure 3 (panels 3B, 3C, 3D).

The script is self-contained for the Python part of the package and needs only
numpy, pandas and scipy (no matplotlib).  It reads the minimal inputs:

  manual_labels/source/Figure_3/Islet_1_1 counting.nb    (representative islet, 3B)
  manual_labels/derived/ablation_reanalysis_source.csv  (18-islet source, 3C/3D)
  manual_labels/source/Figure_3/manual_scoring_detail.nb (manual wave-by-wave scoring)

and writes all curated tables used for the final panels to

  results/tables/   plot-ready tables, paired tests, effect sizes, robustness

Cohort: the 18-islet pre-screening cohort
  Islet_1_1, 2_6, 3_1, 3_2, 3_3, 4_1, 4_2, 5_1, 5_2, 6_1, 6_2, 7_2,
  10_1, 10_2, 10_4, 11_1, 12_1, 12_2
All 18 islets enter the analysis.

Run from anywhere:
    python code/build_fig3_result_tables.py
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest, t as tdist, ttest_rel, wilcoxon

FIG_ROOT = Path(__file__).resolve().parents[1]
SIMPLIFIED = FIG_ROOT.parent
MANUAL_SOURCE = SIMPLIFIED / "manual_labels" / "source" / "Figure_3"
MANUAL_DERIVED = SIMPLIFIED / "manual_labels" / "derived"
SOURCE_CSV = MANUAL_DERIVED / "ablation_reanalysis_source.csv"
SCORING_NB = MANUAL_SOURCE / "manual_scoring_detail.nb"
NB_3B = MANUAL_SOURCE / "Islet_1_1 counting.nb"
TABLES = FIG_ROOT / "results" / "tables"
TABLES.mkdir(parents=True, exist_ok=True)


# --------------------------------------------------------------------------- config
COHORT = [
    "Islet_1_1", "Islet_2_6", "Islet_3_1", "Islet_3_2", "Islet_3_3",
    "Islet_4_1", "Islet_4_2", "Islet_5_1", "Islet_5_2", "Islet_6_1",
    "Islet_6_2", "Islet_7_2", "Islet_10_1", "Islet_10_2", "Islet_10_4",
    "Islet_11_1", "Islet_12_1", "Islet_12_2",
]

# 3B is Islet_1_1: site 1 is the targeted delta-associated region, sites 2-3
# are pre-existing WIS, sites 4-6 are newly emerged WIS.
SITE_ROLE_3B = {
    1: "targeted delta-associated region",
    2: "pre-existing WIS",
    3: "pre-existing WIS",
    4: "newly emerged WIS",
    5: "newly emerged WIS",
    6: "newly emerged WIS",
}


# --------------------------------------------------------------------------- helpers
def mouse_of(islet: str) -> str:
    """Mouse label inferred from the islet ID (Islet_<mouse>_<islet>)."""
    return "M" + islet.split("_")[1]


def linearize(text: str) -> str:
    """Join the quoted string tokens of a Mathematica box expression."""
    text = text.replace("\\\r\n", "").replace("\\\n", "")
    return "".join(re.findall(r'"((?:[^"\\]|\\.)*)"', text, re.DOTALL))


def get_list(linear: str, name: str):
    """Extract the integer list assigned to ``name`` in linearised notebook text."""
    i = linear.index(name)
    j = linear.index("=", i)
    k = linear.index(";", j)
    cleaned = "".join(ch for ch in linear[j + 1:k] if ch in "0123456789,{}")
    return eval(cleaned.replace("{", "[").replace("}", "]"))


def countf(events):
    """Weighted site counts: an event tied between sites contributes 1/len to each."""
    counts: dict[int, float] = {}
    for e in events:
        if isinstance(e, list):
            for x in e:
                counts[x] = counts.get(x, 0.0) + 1.0 / len(e)
        else:
            counts[e] = counts.get(e, 0.0) + 1.0
    n = len(events)
    return {k: v / n for k, v in counts.items()}, counts, n


def entropy(p: dict[int, float]) -> float:
    return float(-sum(v * np.log(v) for v in p.values() if v > 0))


def paired_stats(x, y, label: str, note: str = "") -> dict:
    """Paired before -> after statistics: t test, Wilcoxon, sign test, 95% CI, dz."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    d = y - x
    n = len(d)
    sd = d.std(ddof=1)
    ci = tdist.interval(0.95, n - 1, loc=d.mean(), scale=sd / np.sqrt(n))
    tt = ttest_rel(y, x)
    wx = wilcoxon(y, x)
    up, down, tie = int((d > 0).sum()), int((d < 0).sum()), int((d == 0).sum())
    sign_p = binomtest(min(up, down), up + down, 0.5).pvalue if (up + down) else np.nan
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
        "two_sided_sign_test_p": float(sign_p),
        "note": note,
    }


def write_csv(df: pd.DataFrame, path: Path) -> None:
    df.to_csv(path, index=False, lineterminator="\n")
    print(f"wrote {path.relative_to(FIG_ROOT)}  ({len(df)} rows)")


# --------------------------------------------------------------------------- 3B
def build_3b() -> None:
    """Representative islet (Islet_1_1): WIS site distributions before vs after."""
    nb = linearize(NB_3B.read_text(encoding="utf-8", errors="replace"))
    before_events = get_list(nb, "islet1110G")
    after_events = get_list(nb, "islet11abla")
    pb, cb, n_before = countf(before_events)
    pa, ca, n_after = countf(after_events)
    sites = list(range(1, 7))

    rows = []
    for s in sites:
        rows.append({
            "site": s,
            "role": SITE_ROLE_3B[s],
            "is_target": s == 1,
            "before_count": cb.get(s, 0.0),
            "after_count": ca.get(s, 0.0),
            "before_fraction": pb.get(s, 0.0),
            "after_fraction": pa.get(s, 0.0),
        })
    site_df = pd.DataFrame(rows)
    write_csv(site_df, TABLES / "3B_WIS_site_fractions.csv")

    groups = {
        "Targeted delta-associated region (site 1)": [1],
        "Pre-existing WIS (sites 2-3)": [2, 3],
        "Newly emerged WIS (sites 4-6)": [4, 5, 6],
    }
    grows = []
    for name, ss in groups.items():
        m = site_df[site_df["site"].isin(ss)]
        grows.append({
            "group": name,
            "sites": "+".join(str(s) for s in ss),
            "before_count": float(m.before_count.sum()),
            "after_count": float(m.after_count.sum()),
            "before_fraction": float(m.before_fraction.sum()),
            "after_fraction": float(m.after_fraction.sum()),
        })
    grouped = pd.DataFrame(grows)
    write_csv(grouped, TABLES / "3B_WIS_grouped_fractions.csv")

    summary = pd.DataFrame([{
        "islet": "Islet_1_1",
        "n_before": n_before,
        "n_after": n_after,
        "n_sites_before": int((site_df.before_count > 0).sum()),
        "n_sites_after": int((site_df.after_count > 0).sum()),
        "target_site": 1,
        "target_before": float(pb.get(1, 0.0)),
        "target_after": float(pa.get(1, 0.0)),
        "preexisting_nontarget_before": float(sum(pb.get(s, 0.0) for s in (2, 3))),
        "preexisting_nontarget_after": float(sum(pa.get(s, 0.0) for s in (2, 3))),
        "newly_emerged_before": 0.0,
        "newly_emerged_after": float(sum(pa.get(s, 0.0) for s in (4, 5, 6))),
        "entropy_before": entropy(pb),
        "entropy_after": entropy(pa),
        "source": "manual_labels/source/Figure_3/Islet_1_1 counting.nb (weighted tie counts, 1/n per tied site)",
    }])
    write_csv(summary, TABLES / "3B_representative_islet_summary.csv")


# --------------------------------------------------------------------------- 3C/3D
def build_3cd() -> None:
    src = pd.read_csv(SOURCE_CSV)
    if list(src["islet"]) != COHORT:
        raise ValueError("ablation_reanalysis_source.csv does not contain exactly the 18-islet cohort in order")
    if len(src) != 18:
        raise ValueError(f"expected 18 islets, found {len(src)}")

    # ---- validate the manual notebook against the derived source table ----
    nb = linearize(SCORING_NB.read_text(encoding="utf-8", errors="replace"))
    events = {}
    for islet in COHORT:
        base = "islet" + islet.replace("Islet_", "").replace("_", "")
        pb, _, n_b = countf(get_list(nb, base + "10G"))
        pa, _, n_a = countf(get_list(nb, base + "abla"))
        events[islet] = dict(before=pb, after=pa, n_before=n_b, n_after=n_a)

    for _, r in src.iterrows():
        p = events[r.islet]
        ts = [int(x) for x in str(r.target_set).split("+")]
        if p["n_before"] != r.n_before or p["n_after"] != r.n_after:
            raise ValueError(f"{r.islet}: wave counts differ between notebook and source table")
        if abs(sum(p["before"].get(t, 0.0) for t in ts) - r.target_before) > 1e-9:
            raise ValueError(f"{r.islet}: target_before differs between notebook and source table")
        if abs(sum(p["after"].get(t, 0.0) for t in ts) - r.target_after) > 1e-9:
            raise ValueError(f"{r.islet}: target_after differs between notebook and source table")
    print("notebook validation: 18/18 islets reproduce the source table (counts and target fractions)")

    # ---- per-islet 3C table + category decomposition ----
    rows_3c, rows_cat, rows_new = [], [], []
    for _, r in src.iterrows():
        p = events[r.islet]
        ts = [int(x) for x in str(r.target_set).split("+")]
        pb, pa, na = p["before"], p["after"], p["n_after"]
        new_sites = sorted(set(pa) - set(pb))
        existing_sites = [s for s in pb if s not in ts]
        pre_events = events[r.islet]
        # post-wave composition in wave units (fractional weights * n_after)
        aff = get_list(nb, "islet" + r.islet.replace("Islet_", "").replace("_", "") + "abla")
        target_involving = 0
        sole_target = 0
        for e in aff:
            origin = e if isinstance(e, list) else [e]
            if any(t in origin for t in ts):
                target_involving += 1
            if all(t in ts for t in origin):
                sole_target += 1
        rows_3c.append({
            "islet": r.islet, "mouse": mouse_of(r.islet),
            "n_before": int(r.n_before), "n_after": int(r.n_after),
            "target_set": str(r.target_set),
            "target_before": float(r.target_before),
            "target_after": float(r.target_after),
            "target_delta": float(r.target_after - r.target_before),
        })
        rows_cat.append({
            "islet": r.islet,
            "n_before": int(r.n_before), "n_after": int(r.n_after),
            "target_before": float(r.target_before), "target_after": float(r.target_after),
            "preexisting_nontarget_before": float(sum(pb.get(s, 0.0) for s in existing_sites)),
            "preexisting_nontarget_after": float(sum(pa.get(s, 0.0) for s in existing_sites)),
            "newly_emerged_before": 0.0,
            "newly_emerged_after": float(sum(pa.get(s, 0.0) for s in new_sites)),
            "new_sites": ",".join(str(s) for s in new_sites),
            "n_target_waves_after": float(sum(pa.get(t, 0.0) for t in ts) * na),
            "n_preexisting_nontarget_waves_after": float(sum(pa.get(s, 0.0) for s in existing_sites) * na),
            "n_newly_emerged_waves_after": float(sum(pa.get(s, 0.0) for s in new_sites) * na),
            "n_post_waves_target_involving": target_involving,
            "n_post_waves_sole_target": sole_target,
        })
        rows_new.append({
            "islet": r.islet,
            "new_sites": ",".join(str(s) for s in new_sites),
            "newly_emerged_fraction": float(sum(pa.get(s, 0.0) for s in new_sites)),
        })

    df3c = pd.DataFrame(rows_3c)
    dfcat = pd.DataFrame(rows_cat)
    dfnew = pd.DataFrame(rows_new)
    write_csv(df3c, TABLES / "3C_targeted_site_per_islet.csv")
    write_csv(dfcat, TABLES / "3C_WIS_categories_per_islet.csv")
    write_csv(dfnew, TABLES / "3C_newly_emerged_per_islet.csv")

    # ---- 3D competitor set (baseline-only, unique strongest non-target site) ----
    comp = src[(src.n_strongest_ties == 1) & src.secondary_before.notna() & src.secondary_after.notna()].copy()
    comp["closure_expected_after"] = comp.secondary_before * (1 - comp.target_after) / (1 - comp.target_before)
    df3d = pd.DataFrame({
        "islet": comp.islet,
        "mouse": comp.islet.map(mouse_of),
        "n_before": comp.n_before.astype(int),
        "n_after": comp.n_after.astype(int),
        "target_set": comp.target_set.astype(str),
        "target_before": comp.target_before.astype(float),
        "target_after": comp.target_after.astype(float),
        "competitor_sites": comp.strongest_nontarget_sites.astype(str),
        "competitor_before": comp.secondary_before.astype(float),
        "competitor_after": comp.secondary_after.astype(float),
        "competitor_delta": (comp.secondary_after - comp.secondary_before).astype(float),
        "closure_expected_after": comp.closure_expected_after.astype(float),
        "observed_minus_closure": (comp.secondary_after - comp.closure_expected_after).astype(float),
    })
    write_csv(df3d, TABLES / "3D_competitor_per_islet.csv")

    # ---- sample manifest ----
    manifest = pd.DataFrame({
        "islet": src.islet,
        "mouse": src.islet.map(mouse_of),
        "n_before": src.n_before.astype(int),
        "n_after": src.n_after.astype(int),
        "target_set": src.target_set.astype(str),
        "note": src.note.fillna(""),
        "in_3C_targeted_site": True,
        "in_3D_competitor": src.islet.isin(comp.islet),
    })
    write_csv(manifest, TABLES / "3CD_sample_manifest.csv")

    # ---- paired tests ----
    st3c = paired_stats(df3c.target_before, df3c.target_after,
                        "targeted_delta_associated_site",
                        "Primary set: all 18 islets in the 18-islet pre-screening cohort.")
    st3d = paired_stats(df3d.competitor_before, df3d.competitor_after,
                        "strongest_preexisting_nontarget_competitor",
                        "n=15; competitor defined from baseline only after excluding target sites; "
                        "ties (n=2) or no non-target alternative (n=1) are not testable and are not included.")
    write_csv(pd.DataFrame([st3c]), TABLES / "3C_targeted_site_paired_tests.csv")
    write_csv(pd.DataFrame([st3d]), TABLES / "3D_competitor_paired_tests.csv")

    sens = df3c[df3c.n_after >= 10]
    st_sens = paired_stats(sens.target_before, sens.target_after,
                           "target_sensitivity_n_after_ge_10",
                           "Sensitivity: excludes Islet_4_1 (n_after=9) from the 18-islet primary set.")
    write_csv(pd.DataFrame([st_sens]), TABLES / "3C_sensitivity_n_after_ge_10.csv")

    # ---- summary plot table (medians shown on the final panels) ----
    summary = pd.DataFrame([
        {"panel": "3C", "comparison": "Targeted delta-associated WI occupancy", "n": len(df3c),
         "before_median": float(df3c.target_before.median()), "after_median": float(df3c.target_after.median()),
         "before_mean": float(df3c.target_before.mean()), "after_mean": float(df3c.target_after.mean()),
         "paired_t_p": st3c["paired_p"], "wilcoxon_p": st3c["wilcoxon_p"], "n_decrease": st3c["n_decrease"], "n_increase": st3c["n_increase"]},
        {"panel": "3D", "comparison": "Strongest pre-existing WI occupancy", "n": len(df3d),
         "before_median": float(df3d.competitor_before.median()), "after_median": float(df3d.competitor_after.median()),
         "before_mean": float(df3d.competitor_before.mean()), "after_mean": float(df3d.competitor_after.mean()),
         "paired_t_p": st3d["paired_p"], "wilcoxon_p": st3d["wilcoxon_p"], "n_decrease": st3d["n_decrease"], "n_increase": st3d["n_increase"]},
        {"panel": "3C (descriptive)", "comparison": "Newly emerged WIS occupancy", "n": len(dfnew),
         "before_median": 0.0, "after_median": float(dfnew.newly_emerged_fraction.median()),
         "before_mean": 0.0, "after_mean": float(dfnew.newly_emerged_fraction.mean()),
         "paired_t_p": np.nan, "wilcoxon_p": np.nan, "n_decrease": np.nan, "n_increase": np.nan},
    ])
    write_csv(summary, TABLES / "3CD_summary_plot_table.csv")

    # ---- mouse-level sensitivity (mouse inferred from islet ID prefix) ----
    m3c = df3c.groupby("mouse", sort=False)[["target_before", "target_after"]].mean()
    m3c["n_islets"] = df3c.groupby("mouse", sort=False).size()
    m3d = df3d.groupby("mouse", sort=False)[["competitor_before", "competitor_after"]].mean()
    m3d["n_islets"] = df3d.groupby("mouse", sort=False).size()
    mouse_rows = []
    for m in sorted(set(m3c.index) | set(m3d.index), key=lambda x: int(x[1:])):
        mouse_rows.append({
            "mouse": m,
            "n_islets_3C": int(m3c.loc[m, "n_islets"]) if m in m3c.index else 0,
            "target_before": float(m3c.loc[m, "target_before"]) if m in m3c.index else np.nan,
            "target_after": float(m3c.loc[m, "target_after"]) if m in m3c.index else np.nan,
            "n_islets_3D": int(m3d.loc[m, "n_islets"]) if m in m3d.index else 0,
            "competitor_before": float(m3d.loc[m, "competitor_before"]) if m in m3d.index else np.nan,
            "competitor_after": float(m3d.loc[m, "competitor_after"]) if m in m3d.index else np.nan,
        })
    mouse_df = pd.DataFrame(mouse_rows)
    write_csv(mouse_df, TABLES / "3CD_mouse_level_per_mouse.csv")
    mouse_tests = []
    for label, b, a in [("targeted_delta_associated_site", "target_before", "target_after"),
                        ("strongest_preexisting_nontarget_competitor", "competitor_before", "competitor_after")]:
        sub = mouse_df.dropna(subset=[b, a])
        s = paired_stats(sub[b], sub[a], label,
                         "Mouse-level sensitivity; mouse inferred from the first index of the islet ID "
                         "(10 mice; no explicit animal table is archived).")
        mouse_tests.append(s)
    write_csv(pd.DataFrame(mouse_tests), TABLES / "3CD_mouse_level_tests.csv")

    # ---- leave-one-islet-out sensitivity ----
    loo_rows = []
    for label, df, b, a in [("targeted_delta_associated_site", df3c, "target_before", "target_after"),
                            ("strongest_preexisting_nontarget_competitor", df3d, "competitor_before", "competitor_after")]:
        for i in range(len(df)):
            sub = df.drop(df.index[i])
            loo_rows.append({
                "analysis": label,
                "omitted_islet": df.iloc[i]["islet"],
                "n_remaining": len(sub),
                "paired_p": float(ttest_rel(sub[a].astype(float), sub[b].astype(float)).pvalue),
            })
    loo = pd.DataFrame(loo_rows)
    write_csv(loo, TABLES / "3CD_leave_one_out_per_islet.csv")
    loo_sum = (loo.groupby("analysis", sort=False)
               .agg(n_islets=("omitted_islet", "size"), min_paired_p=("paired_p", "min"),
                    max_paired_p=("paired_p", "max"))
               .reset_index())
    loo_sum["all_p_below_0_05"] = loo_sum.max_paired_p < 0.05
    write_csv(loo_sum, TABLES / "3CD_leave_one_out_summary.csv")

    # ---- compositional-closure consistency check for 3D ----
    diff = (df3d.competitor_after - df3d.closure_expected_after).to_numpy(float)
    n_c = len(diff)
    sd_c = diff.std(ddof=1)
    ci_c = tdist.interval(0.95, n_c - 1, loc=diff.mean(), scale=sd_c / np.sqrt(n_c))
    tt_c = ttest_rel(df3d.competitor_after, df3d.closure_expected_after)
    closure = {
        "analysis": "observed_vs_closure_expected_competitor_after",
        "n": n_c,
        "observed_mean_after": float(df3d.competitor_after.mean()),
        "closure_expected_mean_after": float(df3d.closure_expected_after.mean()),
        "observed_minus_closure_mean": float(diff.mean()),
        "ci95_low": float(ci_c[0]),
        "ci95_high": float(ci_c[1]),
        "paired_t": float(tt_c.statistic),
        "paired_p": float(tt_c.pvalue),
        "closure_expected_n_increase": int((df3d.closure_expected_after > df3d.competitor_before).sum()),
        "observed_n_increase": int((df3d.competitor_after > df3d.competitor_before).sum()),
        "observed_vs_closure_n_up": int((df3d.competitor_after > df3d.closure_expected_after).sum()),
        "observed_vs_closure_n_down": int((df3d.competitor_after < df3d.closure_expected_after).sum()),
        "observed_vs_closure_n_tie": int((df3d.competitor_after == df3d.closure_expected_after).sum()),
        "note": "Closure expectation C_a = C_b * (1 - T_a) / (1 - T_b): what the competitor share "
                "would be if only the targeted share were removed and all other shares renormalised. "
                "A non-significant difference means the 3D increase is consistent with closure.",
    }
    write_csv(pd.DataFrame([closure]), TABLES / "3D_closure_consistency_summary.csv")
    write_csv(df3d[["islet", "competitor_before", "competitor_after", "closure_expected_after",
                    "observed_minus_closure"]], TABLES / "3D_closure_consistency_per_islet.csv")

    # ---- post-ablation wave composition (descriptive / QC) ----
    n_post = int(dfcat.n_after.sum())
    n_pre = int(dfcat.n_before.sum())
    target_waves = float(dfcat.n_target_waves_after.sum())
    existing_waves = float(dfcat.n_preexisting_nontarget_waves_after.sum())
    new_waves = float(dfcat.n_newly_emerged_waves_after.sum())
    tgt_inv = int(dfcat.n_post_waves_target_involving.sum())
    sole_tgt = int(dfcat.n_post_waves_sole_target.sum())
    excl_31 = dfcat[dfcat.islet != "Islet_3_1"]
    comp_names = set(comp.islet)
    comp_rows = dfcat[dfcat.islet.isin(comp_names)]
    eligible = src[src.strongest_nontarget_sites.notna()]
    comp_rows_out = [
        ("pre_waves_total", n_pre, n_pre, 1.0, "All manually scored pre-ablation waves (18 islets)."),
        ("post_waves_total", n_post, n_post, 1.0, "All manually scored post-ablation waves (18 islets)."),
        ("post_target_weight", target_waves, n_post, target_waves / n_post,
         "Sum of 1/n target weights in post waves (equals target_after * n_after summed)."),
        ("post_waves_with_any_target_origin", tgt_inv, n_post, tgt_inv / n_post,
         "Post waves whose origin set contains at least one targeted site."),
        ("post_waves_sole_target", sole_tgt, n_post, sole_tgt / n_post,
         "Post waves whose origin set consists only of targeted site(s)."),
        ("post_existing_nontarget_weight", existing_waves, n_post, existing_waves / n_post,
         "Weight from pre-existing non-target sites (after ablation)."),
        ("post_new_site_weight", new_waves, n_post, new_waves / n_post,
         "Weight from sites not observed before ablation (newly emerged WIS)."),
        ("post_new_site_weight_excluding_Islet_3_1", float(excl_31.n_newly_emerged_waves_after.sum()),
         int(excl_31.n_after.sum()),
         float(excl_31.n_newly_emerged_waves_after.sum() / excl_31.n_after.sum()),
         "Islet_3_1 had no pre-existing non-target site; all its post waves are new-site waves."),
        ("post_new_site_weight_competitor15", float(comp_rows.n_newly_emerged_waves_after.sum()),
         int(comp_rows.n_after.sum()),
         float(comp_rows.n_newly_emerged_waves_after.sum() / comp_rows.n_after.sum()),
         "New-site share restricted to the 15 islets included in the 3D competitor test."),
        ("post_ablation_dominant_preexisting", int(eligible.postdom_preexisting.astype(bool).sum()),
         int(len(eligible)), float(eligible.postdom_preexisting.astype(bool).sum() / len(eligible)),
         "Post-ablation dominant origin already detectable at baseline (17/17 eligible)."),
        ("post_ablation_dominant_target", int(eligible.postdom_is_target.astype(bool).sum()),
         int(len(eligible)), float(eligible.postdom_is_target.astype(bool).sum() / len(eligible)),
         "Post-ablation dominant origin is a targeted site (0/17 eligible)."),
    ]
    comp_df = pd.DataFrame(comp_rows_out, columns=["metric", "numerator", "denominator", "fraction", "note"])
    write_csv(comp_df, TABLES / "3CD_post_ablation_wave_composition.csv")

    print("\n--- primary results ---")
    print(pd.DataFrame([st3c, st3d])[
        ["analysis", "n", "before_median", "after_median", "before_mean", "after_mean",
         "mean_change_after_minus_before", "paired_t", "paired_p", "cohen_dz",
         "n_increase", "n_decrease", "wilcoxon_p"]].to_string(index=False))
    print("\n--- closure consistency (3D) ---")
    print(pd.DataFrame([closure])[["n", "observed_mean_after", "closure_expected_mean_after",
                                   "observed_minus_closure_mean", "ci95_low", "ci95_high", "paired_p",
                                   "closure_expected_n_increase", "observed_n_increase"]].to_string(index=False))
    print("\n--- post-ablation wave composition ---")
    print(comp_df.round(4).to_string(index=False))


def main() -> None:
    build_3b()
    build_3cd()
    print("\nDone: Figure 3 result tables written to results/tables/.")


if __name__ == "__main__":
    main()
