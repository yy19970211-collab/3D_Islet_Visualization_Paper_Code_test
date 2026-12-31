r"""Figure S10 — CYN: per-islet wave-initiation-site probability distribution.

Cohort (>=5 classifiable waves in both conditions): CYN 16 islets
(M4-I2 excluded: only 4 classifiable waves after treatment).
Input events are the shared final manual annotation in
Simplified_Code_SI/manual_labels/derived (read-only).

Weighting (matches Figure 3C/D and Figure 4E/F; Mathematica countf logic):
    for each classifiable wave with simultaneous origins {s1,...,sk}, each origin
    site receives a 1/k share; the probability of site s in a condition is the
    summed share divided by the number of classifiable waves, so the per-condition
    site probabilities sum to 1.  Sites containing delta cells (is_delta = 1;
    categories deltaFRCs or delta) are delta-associated; summing their probabilities
    reproduces Figure 4F P_delta exactly.

Inputs (read-only, shared at Simplified_Code_SI/manual_labels/derived):
    wave_events.csv
    site_identity.csv
    fig4_islet_summary.csv
    fig4_statistics.csv

Outputs (flat tables in Figure_4/Sfigure_10/results/tables/):
    S10_CYN_per_islet_site_probabilities.csv
    S10_CYN_per_islet_delta_occupancy.csv
    S10_CYN_consistency_summary.csv
    S10_CYN_delta_occupancy_statistics.csv

Run:  python Figure_4/Sfigure_10/code/fig4_per_islet_probabilities.py
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

PANEL = "S10"
DRUG = "CYN"
LABEL = "CYN"

SF = Path(__file__).resolve().parents[1]
FIG4 = SF.parent
PKG = FIG4.parent
MAN = PKG / "manual_labels" / "derived"
OUT_PLOT = SF / "results" / "tables"
OUT_STAT = SF / "results" / "tables"
OUT_PLOT.mkdir(parents=True, exist_ok=True)
OUT_STAT.mkdir(parents=True, exist_ok=True)

POST = f"10G+{DRUG}"
EXPECTED_N = 23 if DRUG == "GCG" else 16


def classifiable(events, drug, islet, condition):
    d = events[(events.drug == drug) & (events.islet == islet) &
               (events.condition == condition)]
    d = d[~((d.round_r == 1) | d.origins.isna() | (d.origins.astype(str).str.strip() == ""))]
    return d


def site_probabilities(events, identity, drug, islet):
    """Return {site: (p10G, pdrug, category, is_delta)} with 1/k shares."""
    cat = {(r.drug, r.islet, int(r.site)): (str(r.category), int(r.is_delta))
           for r in identity.itertuples()}
    out: dict[int, list] = {}
    for cond, slot in (("10G", 0), (POST, 1)):
        d = classifiable(events, drug, islet, cond)
        n = len(d)
        mass: dict[int, float] = {}
        for r in d.itertuples():
            sites = [int(x) for x in str(r.origins).split(";")]
            for s in sites:
                mass[s] = mass.get(s, 0.0) + 1.0 / len(sites)
        for s, m in mass.items():
            vals = out.setdefault(s, [0.0, 0.0, "", 0])
            vals[slot] = m / n if n else 0.0
    for s, vals in out.items():
        c, isd = cat.get((drug, islet, s), ("", 0))
        vals[2], vals[3] = c, isd
    return out, len(classifiable(events, drug, islet, "10G")), len(classifiable(events, drug, islet, POST))


def paired_stats(x, y):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    d = y - x
    w = stats.wilcoxon(y, x)
    t = stats.ttest_rel(y, x)
    nz = int((d != 0).sum())
    return dict(
        n=len(x), median_10G_pct=100 * float(np.median(x)),
        median_drug_pct=100 * float(np.median(y)),
        mean_10G_pct=100 * float(x.mean()), mean_drug_pct=100 * float(y.mean()),
        mean_change_pp=100 * float(d.mean()), median_change_pp=100 * float(np.median(d)),
        up=int((d > 0).sum()), down=int((d < 0).sum()), same=int((d == 0).sum()),
        paired_t=float(t.statistic), paired_p=float(t.pvalue),
        wilcoxon_W=float(w.statistic), wilcoxon_p=float(w.pvalue),
        sign_p=float(stats.binomtest(int((d > 0).sum()), nz, 0.5).pvalue) if nz else np.nan,
    )


def main():
    events = pd.read_csv(MAN / "wave_events.csv")
    identity = pd.read_csv(MAN / "site_identity.csv")
    isum = pd.read_csv(MAN / "fig4_islet_summary.csv")
    inc = isum[(isum.drug == DRUG) & (isum.included)].sort_values(["mouse", "islet"])
    islets = inc.islet.tolist()
    if len(islets) != EXPECTED_N:
        raise SystemExit(f"ERROR: expected {EXPECTED_N} included islets, found {len(islets)}")

    prob_rows, occ_rows = [], []
    for isl in islets:
        mouse = int(inc.loc[inc.islet == isl, "mouse"].iloc[0])
        probs, n10, nd = site_probabilities(events, identity, DRUG, isl)
        for s in sorted(probs):
            p10, pdrug, category, isd = probs[s]
            prob_rows.append(dict(drug=DRUG, islet=isl, mouse=mouse, site=s,
                                  site_category=category, is_delta=isd,
                                  probability_10G=p10, probability_drug=pdrug,
                                  change_pp=100 * (pdrug - p10),
                                  n_classifiable_10G=n10,
                                  n_classifiable_drug=nd))
        d10 = sum(v[0] for v in probs.values() if v[3] == 1)
        dd = sum(v[1] for v in probs.values() if v[3] == 1)
        occ_rows.append(dict(drug=DRUG, islet=isl, mouse=mouse,
                             n_classifiable_10G=n10, n_classifiable_drug=nd,
                             delta_occupancy_10G=d10, delta_occupancy_drug=dd,
                             change_pp=100 * (dd - d10),
                             direction="Up" if dd > d10 else ("Down" if dd < d10 else "Same")))

    probs_df = pd.DataFrame(prob_rows)
    occ_df = pd.DataFrame(occ_rows)
    probs_df.to_csv(OUT_PLOT / f"{PANEL}_{LABEL}_per_islet_site_probabilities.csv",
                    index=False, lineterminator="\n")
    occ_df.to_csv(OUT_PLOT / f"{PANEL}_{LABEL}_per_islet_delta_occupancy.csv",
                  index=False, lineterminator="\n")

    # ---------------- consistency summary ----------------
    sum10 = probs_df.groupby("islet")["probability_10G"].sum()
    sumd = probs_df.groupby("islet")["probability_drug"].sum()
    dsum = probs_df[probs_df.is_delta == 1].groupby("islet")[
        ["probability_10G", "probability_drug"]].sum()
    ref = inc.set_index("islet")
    delta_diff = max(
        float((dsum["probability_10G"] - ref["10G_delta_fraction"]).abs().max()),
        float((dsum["probability_drug"] - ref["drug_delta_fraction"]).abs().max()),
    )
    label_bad = 0  # is_delta copied from site_identity by construction
    consistency = dict(
        panel=PANEL, drug=DRUG, n_islets=len(islets), expected_n_islets=EXPECTED_N,
        n_sites=len(probs_df), n_islets_sum_10G_not_1=int((sum10 - 1).abs().gt(1e-6).sum()),
        n_islets_sum_drug_not_1=int((sumd - 1).abs().gt(1e-6).sum()),
        max_abs_sum_error_10G=float((sum10 - 1).abs().max()),
        max_abs_sum_error_drug=float((sumd - 1).abs().max()),
        max_abs_delta_occupancy_mismatch=delta_diff,
        n_label_mismatch=label_bad,
        status=("PASS" if int((sum10 - 1).abs().gt(1e-6).sum()) == 0
                and int((sumd - 1).abs().gt(1e-6).sum()) == 0
                and delta_diff < 1e-6 and len(islets) == EXPECTED_N else "FAIL"),
    )
    pd.DataFrame([consistency]).to_csv(OUT_STAT / f"{PANEL}_{LABEL}_consistency_summary.csv",
                                       index=False, lineterminator="\n")

    # ---------------- group-level delta occupancy statistics (matches 4E/F) ----------------
    st = paired_stats(occ_df["delta_occupancy_10G"], occ_df["delta_occupancy_drug"])
    st = {"panel": PANEL, "drug": DRUG, "metric": "1/n delta-associated origin occupancy",
          "cohort": "primary (included islets)", **st}
    # cross-check against the canonical fig4_statistics.csv islet_primary row
    canon_path = MAN / "fig4_statistics.csv"
    if canon_path.exists():
        c = pd.read_csv(canon_path)
        c = c[(c.drug == DRUG) & (c.analysis == "islet_primary")].iloc[0]
        st["canonical_median_10G_pct"] = 100 * float(c.median_10G)
        st["canonical_median_drug_pct"] = 100 * float(c.median_drug)
        st["canonical_paired_p"] = float(c.paired_p)
        st["canonical_up_down"] = f"{int(c.up)}/{int(c.down)}"
        if abs(st["median_10G_pct"] - st["canonical_median_10G_pct"]) > 1e-9 or \
           abs(st["median_drug_pct"] - st["canonical_median_drug_pct"]) > 1e-9 or \
           abs(st["paired_p"] - st["canonical_paired_p"]) > 1e-9:
            raise SystemExit("ERROR: per-islet delta occupancy does not reproduce fig4_statistics.csv")
    pd.DataFrame([st]).to_csv(OUT_STAT / f"{PANEL}_{LABEL}_delta_occupancy_statistics.csv",
                              index=False, lineterminator="\n")

    print(f"{PANEL} {LABEL}: {len(islets)} islets, {len(probs_df)} site rows; "
          f"max |sum-1| = {consistency['max_abs_sum_error_10G']:.2e}/{consistency['max_abs_sum_error_drug']:.2e}; "
          f"max delta mismatch = {delta_diff:.2e}; status = {consistency['status']}")
    print(f"  P_delta: {st['median_10G_pct']:.1f}% -> {st['median_drug_pct']:.1f}% "
          f"({st['up']}/{st['down']} up/down), paired t p = {st['paired_p']:.4g}, "
          f"Wilcoxon p = {st['wilcoxon_p']:.4g}")
    print("  wrote per-islet probability / delta occupancy tables + consistency summary.")


if __name__ == "__main__":
    main()
