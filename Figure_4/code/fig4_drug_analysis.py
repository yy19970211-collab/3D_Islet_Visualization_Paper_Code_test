"""Figure 4E/F — manual delta-associated origin occupancy, 10 mM glucose vs drug.

Primary (manual) analysis:
    GCG 23 islets; CYN 16 islets
    inclusion: >= 5 classifiable waves in BOTH conditions
    excluded: CYN M4-I2 (4 classifiable waves after treatment)

Metric (weighted, 1/n origin occupancy, matching Figure 3C/D and Figure 4E/F):
    For a classifiable wave with origin sites {s1, ..., sk}, each site receives a
    1/k share; a site is delta-associated if it contains delta cells (site_identity
    is_delta = 1).  P_delta = (1/N_waves) * sum_w sum_{s in origins(w)} 1[delta(s)] / k.
    This is the fraction of waves initiated from a delta-associated site, averaged
    over simultaneous origins (NOT the binary "any delta origin" indicator; the
    binary sensitivity is in fig4_robustness.py).

Inputs (shared manual-label tables, read-only, at Simplified_Code_SI/manual_labels/derived):
    wave_events.csv
    site_identity.csv
    fig4_scored_events.csv        (cross-check reference)
    fig4_islet_summary.csv        (cross-check reference)

Outputs (flat tables in Figure_4/results/tables/):
    fig4E_F_manual_per_islet.csv
    fig4E_F_manual_mouse_summary.csv
    fig4E_F_manual_statistics.csv
    fig4E_F_manual_sample_manifest.csv
    fig4E_F_manual_excluded_islets.csv

Run:  python Figure_4/code/fig4_drug_analysis.py
"""
from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import binomtest, t, ttest_rel, wilcoxon

FIG4 = Path(__file__).resolve().parents[1]
PKG = FIG4.parent
MAN = PKG / "manual_labels" / "derived"
OUT = FIG4 / "results" / "tables"
OUT.mkdir(parents=True, exist_ok=True)

MIN_WAVES = 5  # an islet is excluded if either 10G or 10G+drug has < 5 classifiable waves


def score_events(events: pd.DataFrame, identity: pd.DataFrame) -> pd.DataFrame:
    """Add delta_weight (1/n occupancy) and classifiable flag to every wave row."""
    lut = {(r.drug, r.islet, int(r.site)): int(r.is_delta) for r in identity.itertuples()}
    rows = []
    for r in events.itertuples():
        if int(r.round_r) == 1 or pd.isna(r.origins) or str(r.origins).strip() == "":
            w = np.nan
            classifiable = 0
        else:
            sites = [int(x) for x in str(r.origins).split(";")]
            flags = [lut[(r.drug, r.islet, s)] for s in sites]
            w = float(np.mean(flags))
            classifiable = 1
        rows.append({**r._asdict(), "delta_weight": w, "classifiable": classifiable})
    return pd.DataFrame(rows)


def paired_stats(label: str, drug: str, x, y) -> dict:
    """Two-sided paired t-test plus descriptive effect sizes (fractions and %)."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    d = y - x
    n = len(d)
    tt = ttest_rel(y, x)
    w = wilcoxon(y, x)
    sd = d.std(ddof=1) if n > 1 else np.nan
    ci = t.interval(0.95, n - 1, loc=d.mean(), scale=sd / np.sqrt(n)) if n > 1 else (np.nan, np.nan)
    up, down, same = int((d > 0).sum()), int((d < 0).sum()), int((d == 0).sum())
    nz = up + down
    return {
        "analysis": label, "drug": drug, "n": n,
        "mean_10G": x.mean(), "mean_drug": y.mean(),
        "median_10G": np.median(x), "median_drug": np.median(y),
        "mean_change": d.mean(), "ci95_low": ci[0], "ci95_high": ci[1],
        "paired_t": tt.statistic, "paired_p": tt.pvalue,
        "cohen_dz": d.mean() / sd if sd and sd > 0 else np.nan,
        "up": up, "down": down, "same": same,
        "wilcoxon_W": float(w.statistic), "wilcoxon_p": float(w.pvalue),
        "sign_p": float(binomtest(up, nz, 0.5).pvalue) if nz else np.nan,
        # human-readable percentage columns (fraction * 100)
        "median_change": float(np.median(d)),
        "median_10G_pct": 100 * float(np.median(x)),
        "median_drug_pct": 100 * float(np.median(y)),
        "mean_10G_pct": 100 * float(x.mean()),
        "mean_drug_pct": 100 * float(y.mean()),
        "mean_change_pp": 100 * float(d.mean()),
        "median_change_pp": 100 * float(np.median(d)),
    }


def main() -> None:
    identity = pd.read_csv(MAN / "site_identity.csv")
    events = pd.read_csv(MAN / "wave_events.csv")
    scored = score_events(events, identity)

    # --- cross-check against the canonical scored-event intermediate ---
    canonical_scored_path = MAN / "fig4_scored_events.csv"
    if canonical_scored_path.exists():
        can = pd.read_csv(canonical_scored_path)
        key = ["drug", "islet", "condition", "event_index"]
        merged = scored.merge(can, on=key, how="outer", suffixes=("_new", "_can"), indicator=True)
        both = merged[merged._merge == "both"]
        max_dw = float((both.delta_weight_new - both.delta_weight_can).abs().max())
        n_cls_new = int(scored.classifiable.sum())
        n_cls_can = int(can.classifiable.sum())
        print(f"cross-check scored events: rows new={len(scored)} canonical={len(can)} "
              f"matched={len(both)} classifiable new={n_cls_new} canonical={n_cls_can} "
              f"max |delta_weight diff|={max_dw:.3g}")
        if len(merged) != len(scored) or n_cls_new != n_cls_can or max_dw > 1e-12:
            raise SystemExit("ERROR: scored events do not reproduce the canonical intermediate")

    # --- per condition: classifiable wave count and weighted delta mass ---
    rows = []
    for (drug, mouse, islet, condition), g in scored.groupby(
            ["drug", "mouse", "islet", "condition"], sort=False):
        n_class = int(g["classifiable"].sum())
        n_round = int((g["round_r"] == 1).sum())
        dw = float(g["delta_weight"].sum(skipna=True))
        frac = dw / n_class if n_class else np.nan
        frac_incl_r = dw / (n_class + n_round) if (n_class + n_round) else np.nan
        rows.append({"drug": drug, "mouse": int(mouse), "islet": islet,
                     "condition": condition, "classifiable_n": n_class, "round_n": n_round,
                     "delta_weight": dw, "delta_fraction": frac,
                     "delta_fraction_including_r": frac_incl_r})
    cond = pd.DataFrame(rows)

    # --- per islet paired summary ---
    isum = []
    for (drug, mouse, islet), g in cond.groupby(["drug", "mouse", "islet"]):
        base = g[g.condition == "10G"].iloc[0]
        post_label = f"10G+{drug}"
        post = g[g.condition == post_label].iloc[0]
        isum.append({
            "drug": drug, "mouse": int(mouse), "islet": islet,
            "10G_classifiable_n": int(base.classifiable_n),
            "drug_classifiable_n": int(post.classifiable_n),
            "10G_round_n": int(base.round_n), "drug_round_n": int(post.round_n),
            "10G_delta_fraction": float(base.delta_fraction),
            "drug_delta_fraction": float(post.delta_fraction),
            "change": float(post.delta_fraction - base.delta_fraction),
            "direction": "Up" if post.delta_fraction > base.delta_fraction else
                         ("Down" if post.delta_fraction < base.delta_fraction else "Same"),
            "min_classifiable_n": int(min(base.classifiable_n, post.classifiable_n)),
            "10G_delta_fraction_including_r": float(base.delta_fraction_including_r),
            "drug_delta_fraction_including_r": float(post.delta_fraction_including_r),
            "change_including_r": float(post.delta_fraction_including_r - base.delta_fraction_including_r),
        })
    isum = pd.DataFrame(isum).sort_values(["drug", "mouse", "islet"])
    isum["included"] = isum["min_classifiable_n"] >= MIN_WAVES

    # --- cross-check per-islet fraction against canonical fig4_islet_summary.csv ---
    can_islet_path = MAN / "fig4_islet_summary.csv"
    if can_islet_path.exists():
        can_isum = pd.read_csv(can_islet_path)
        chk = isum.merge(can_isum, on=["drug", "mouse", "islet"], how="outer",
                         suffixes=("_new", "_can"), indicator=True)
        diff = float((chk["10G_delta_fraction_new"] - chk["10G_delta_fraction_can"]).abs().max())
        diff2 = float((chk["drug_delta_fraction_new"] - chk["drug_delta_fraction_can"]).abs().max())
        print(f"cross-check per-islet fractions: max |10G diff|={diff:.3g}, max |drug diff|={diff2:.3g}")
        if len(chk) != len(isum) or diff > 1e-12 or diff2 > 1e-12:
            raise SystemExit("ERROR: per-islet fractions do not reproduce the canonical summary")

    included = isum[isum.included].copy()
    included.to_csv(OUT / "fig4E_F_manual_per_islet.csv", index=False, lineterminator="\n")

    excluded = isum[~isum.included][
        ["drug", "mouse", "islet", "10G_classifiable_n", "drug_classifiable_n", "min_classifiable_n"]
    ].copy()
    excluded.to_csv(OUT / "fig4E_F_manual_excluded_islets.csv", index=False, lineterminator="\n")

    # sample manifest: all recorded islets with inclusion flag (canonical has 40 rows)
    manifest = isum[
        ["drug", "mouse", "islet", "10G_classifiable_n", "drug_classifiable_n",
         "10G_round_n", "drug_round_n", "min_classifiable_n", "included"]
    ].copy()
    manifest.to_csv(OUT / "fig4E_F_manual_sample_manifest.csv", index=False, lineterminator="\n")

    # mouse-level means over the primary (included) cohort
    msum = included.groupby(["drug", "mouse"], as_index=False).agg(
        islet_n=("islet", "size"),
        mean_10G=("10G_delta_fraction", "mean"),
        mean_drug=("drug_delta_fraction", "mean"),
    )
    msum["change"] = msum["mean_drug"] - msum["mean_10G"]
    msum["direction"] = np.where(msum.change > 0, "Up",
                                 np.where(msum.change < 0, "Down", "Same"))
    msum = msum.sort_values(["drug", "mouse"])
    msum.to_csv(OUT / "fig4E_F_manual_mouse_summary.csv", index=False, lineterminator="\n")

    # --- statistics ---
    stats = []
    for drug in ["GCG", "CYN"]:
        inc = isum[(isum.drug == drug) & isum.included]
        allr = isum[isum.drug == drug]
        stats.append(paired_stats("islet_primary", drug,
                                  inc["10G_delta_fraction"], inc["drug_delta_fraction"]))
        stats.append(paired_stats("islet_sensitivity_all_recorded_islets", drug,
                                  allr["10G_delta_fraction"], allr["drug_delta_fraction"]))
        m = msum[msum.drug == drug]
        stats.append(paired_stats("mouse_mean_primary", drug, m["mean_10G"], m["mean_drug"]))
        ma = allr.groupby("mouse", as_index=False).agg(
            mean_10G=("10G_delta_fraction", "mean"),
            mean_drug=("drug_delta_fraction", "mean"))
        stats.append(paired_stats("mouse_mean_all_recorded", drug, ma["mean_10G"], ma["mean_drug"]))
    c = isum[isum.drug == "CYN"]
    stats.append(paired_stats("islet_sensitivity_include_round_r_in_denominator", "CYN",
                              c["10G_delta_fraction_including_r"],
                              c["drug_delta_fraction_including_r"]))
    stats = pd.DataFrame(stats)
    stats.to_csv(OUT / "fig4E_F_manual_statistics.csv", index=False, lineterminator="\n")

    print("\nExcluded islets (min classifiable waves < %d):" % MIN_WAVES)
    print(excluded.to_string(index=False))
    print("\nPrimary statistics:")
    cols = ["analysis", "drug", "n", "median_10G_pct", "median_drug_pct",
            "median_change_pp", "up", "down", "paired_p"]
    print(stats[cols].to_string(index=False))
    print("\nWrote 5 tables to results/tables/.")


if __name__ == "__main__":
    main()
