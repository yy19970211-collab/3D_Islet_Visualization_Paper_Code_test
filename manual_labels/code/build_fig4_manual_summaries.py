"""Rebuild the eight derived Figure 4 manual tables from the canonical manual inputs.

Inputs (canonical, read-only):
    data/4E_4F_S9_S10_S11/manual/wave_events.csv
    data/4E_4F_S9_S10_S11/manual/site_identity.csv
    data/4E_4F_S9_S10_S11/data/{CYN,GCG}/manifest.csv   (islet <-> fig4_id names)

Outputs (default: data/4E_4F_S9_S10_S11/manual/):
    fig4_scored_events.csv
    fig4_islet_summary.csv
    fig4_excluded_islets.csv
    fig4_mouse_summary.csv
    fig4_sample_manifest.csv
    fig4_statistics.csv
    CYN_manual.csv
    GCG_manual.csv

Rules
-----
* A wave is classifiable when ``round_r == 0`` and its origin list is non-empty.
  For a wave with simultaneous origins {s1,...,sk}, each origin site receives a
  1/k share; its delta weight is the mean of ``site_identity.is_delta`` over the
  origin sites.  Round initiations ("r") have no origin identity and contribute
  to n_round only.
* ``10G_delta_fraction = sum(delta_weight) / n_classifiable``.  The
  ``*_including_r`` sensitivity columns use ``n_classifiable + n_round`` as the
  denominator.
* An islet is in the primary cohort when BOTH conditions have at least
  ``MIN_WAVES`` (= 5) classifiable waves.  This yields 23 GCG + 16 CYN islets;
  CYN M4-I2 (4 classifiable drug waves) is excluded.
* ``CYN_manual.csv`` and ``GCG_manual.csv`` are projections of the included rows
  of ``fig4_islet_summary.csv`` (same row order, renamed ``islet``/``fig4_id``
  keys and without the extra summary columns).  ``fig4_id`` is the canonical
  islet key (e.g. ``M1-I1``); the human-readable ``islet`` label (e.g.
  ``Islet_1_1``) is taken from the cohort manifest.  The GCG manifest maps e.g.
  ``M5-I53`` -> ``Islet_5_3``.
* All tables are written with ``\\n`` line endings and no pandas index column;
  ``fig4_scored_events.csv`` keeps the canonical 0-based input row order in its
  ``Index`` column.

This is the package generator for the derived manual tables that were previously
shipped without code.  The statistical logic follows the historical
fig4_drug_analysis.py; the current ``Figure_4/code/fig4_drug_analysis.py``
validates its per-islet results against these canonical intermediates.

Run from the package root:
    python Figure_4/data/4E_4F_S9_S10_S11/analysis/build_fig4_manual_summaries.py
    python Figure_4/data/4E_4F_S9_S10_S11/analysis/build_fig4_manual_summaries.py --check
    python Figure_4/data/4E_4F_S9_S10_S11/analysis/build_fig4_manual_summaries.py --out <dir>
"""
from __future__ import annotations

import argparse
import hashlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import t, ttest_rel

ROOT = Path(__file__).resolve().parents[2]          # Simplified_Code_SI
MAN = ROOT / "manual_labels" / "derived"
COHORT_DATA = ROOT / "Figure_4" / "data" / "4E_4F_S9_S10_S11" / "data"

MIN_WAVES = 5
DRUGS = ("GCG", "CYN")

TABLE_ORDER = (
    "CYN_manual.csv",
    "GCG_manual.csv",
    "fig4_excluded_islets.csv",
    "fig4_islet_summary.csv",
    "fig4_mouse_summary.csv",
    "fig4_sample_manifest.csv",
    "fig4_scored_events.csv",
    "fig4_statistics.csv",
)

# Expected counts for the frozen final v5.1 manual cohort.
EXPECTED_EVENTS = 3502
EXPECTED_ISLETS = 40
EXPECTED_INCLUDED = {"GCG": 23, "CYN": 16}
EXPECTED_EXCLUDED = 1
EXPECTED_STATS_ROWS = 9


def score_events(events: pd.DataFrame, identity: pd.DataFrame) -> pd.DataFrame:
    """Add ``delta_weight`` and ``classifiable`` to every canonical wave row.

    Simultaneous origins are weighted 1/k per origin site.  Round initiations
    and rows without origins are unclassifiable (delta_weight = NaN).
    """
    lut = {(r.drug, r.islet, int(r.site)): int(r.is_delta) for r in identity.itertuples()}
    delta_weight = np.full(len(events), np.nan, dtype=float)
    classifiable = np.zeros(len(events), dtype=int)

    for i, r in enumerate(events.itertuples()):
        if int(r.round_r) == 1 or pd.isna(r.origins) or str(r.origins).strip() == "":
            continue
        sites = [int(x) for x in str(r.origins).split(";")]
        try:
            flags = [lut[(r.drug, r.islet, s)] for s in sites]
        except KeyError as exc:
            raise SystemExit(f"Missing site_identity row for {exc.args[0]}") from exc
        delta_weight[i] = float(np.mean(flags))
        classifiable[i] = 1

    scored = events.copy()
    scored.insert(0, "Index", np.arange(len(events), dtype=np.int64))
    scored["delta_weight"] = delta_weight
    scored["classifiable"] = classifiable
    return scored


def build_condition_table(scored: pd.DataFrame) -> pd.DataFrame:
    """Per islet x condition classifiable counts and weighted delta fractions."""
    rows = []
    for (drug, mouse, islet, condition), g in scored.groupby(
            ["drug", "mouse", "islet", "condition"], sort=False):
        n_class = int(g["classifiable"].sum())
        n_round = int((g["round_r"] == 1).sum())
        dw = float(g["delta_weight"].sum(skipna=True))
        frac = dw / n_class if n_class else np.nan
        frac_incl_r = dw / (n_class + n_round) if (n_class + n_round) else np.nan
        rows.append({
            "drug": drug, "mouse": int(mouse), "islet": islet,
            "condition": condition, "classifiable_n": n_class, "round_n": n_round,
            "delta_weight": dw, "delta_fraction": frac,
            "delta_fraction_including_r": frac_incl_r,
        })
    return pd.DataFrame(rows)


def build_islet_summary(cond: pd.DataFrame) -> pd.DataFrame:
    """Paired 10G vs 10G+drug summary per islet, sorted by drug/mouse/islet."""
    rows = []
    for (drug, mouse, islet), g in cond.groupby(["drug", "mouse", "islet"]):
        base_rows = g[g.condition == "10G"]
        post_rows = g[g.condition == f"10G+{drug}"]
        if base_rows.empty or post_rows.empty:
            raise SystemExit(f"Missing 10G or 10G+{drug} condition for {drug} M{int(mouse)}-{islet}")
        base = base_rows.iloc[0]
        post = post_rows.iloc[0]
        rows.append({
            "drug": drug, "mouse": int(mouse), "islet": islet,
            "10G_classifiable_n": int(base.classifiable_n),
            "drug_classifiable_n": int(post.classifiable_n),
            "10G_round_n": int(base.round_n),
            "drug_round_n": int(post.round_n),
            "10G_delta_fraction": float(base.delta_fraction),
            "drug_delta_fraction": float(post.delta_fraction),
            "change": float(post.delta_fraction - base.delta_fraction),
            "direction": "Up" if post.delta_fraction > base.delta_fraction else
                         ("Down" if post.delta_fraction < base.delta_fraction else "Same"),
            "min_classifiable_n": int(min(base.classifiable_n, post.classifiable_n)),
            "10G_delta_fraction_including_r": float(base.delta_fraction_including_r),
            "drug_delta_fraction_including_r": float(post.delta_fraction_including_r),
            "change_including_r": float(post.delta_fraction_including_r
                                        - base.delta_fraction_including_r),
        })
    isum = pd.DataFrame(rows).sort_values(["drug", "mouse", "islet"])
    isum["included"] = isum["min_classifiable_n"] >= MIN_WAVES
    return isum


def build_mouse_summary(isum: pd.DataFrame) -> pd.DataFrame:
    """Mouse-level means over the primary (included) cohort."""
    msum = isum[isum.included].groupby(["drug", "mouse"], as_index=False).agg(
        islet_n=("islet", "size"),
        mean_10G=("10G_delta_fraction", "mean"),
        mean_drug=("drug_delta_fraction", "mean"),
    )
    msum["change"] = msum["mean_drug"] - msum["mean_10G"]
    msum["direction"] = np.where(msum.change > 0, "Up",
                                 np.where(msum.change < 0, "Down", "Same"))
    return msum


def paired_stats(label: str, drug: str, x, y) -> dict:
    """Two-sided paired t-test and descriptive statistics (canonical schema)."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    d = y - x
    n = len(d)
    tt = ttest_rel(y, x)
    sd = d.std(ddof=1) if n > 1 else np.nan
    ci = t.interval(0.95, n - 1, loc=d.mean(), scale=sd / np.sqrt(n)) if n > 1 else (np.nan, np.nan)
    return {
        "analysis": label, "drug": drug, "n": n,
        "mean_10G": x.mean(), "mean_drug": y.mean(),
        "median_10G": np.median(x), "median_drug": np.median(y),
        "mean_change": d.mean(), "ci95_low": ci[0], "ci95_high": ci[1],
        "paired_t": tt.statistic, "paired_p": tt.pvalue,
        "cohen_dz": d.mean() / sd if sd and sd > 0 else np.nan,
        "up": int((d > 0).sum()), "down": int((d < 0).sum()), "same": int((d == 0).sum()),
    }


def build_statistics(isum: pd.DataFrame, msum: pd.DataFrame) -> pd.DataFrame:
    """Primary and sensitivity paired statistics, GCG then CYN."""
    stats = []
    for drug in DRUGS:
        inc = isum[(isum.drug == drug) & isum.included]
        allr = isum[isum.drug == drug]
        stats.append(paired_stats("islet_primary", drug,
                                  inc["10G_delta_fraction"], inc["drug_delta_fraction"]))
        stats.append(paired_stats("islet_sensitivity_all_recorded_islets", drug,
                                  allr["10G_delta_fraction"], allr["drug_delta_fraction"]))
        # Mouse mean on the primary cohort (matches islet_primary).
        m = msum[msum.drug == drug]
        stats.append(paired_stats("mouse_mean_primary", drug, m["mean_10G"], m["mean_drug"]))
        # Mouse mean on ALL recorded islets (sensitivity).
        ma = allr.groupby("mouse", as_index=False).agg(
            mean_10G=("10G_delta_fraction", "mean"),
            mean_drug=("drug_delta_fraction", "mean"))
        stats.append(paired_stats("mouse_mean_all_recorded", drug,
                                  ma["mean_10G"], ma["mean_drug"]))
    c = isum[isum.drug == "CYN"]
    stats.append(paired_stats("islet_sensitivity_include_round_r_in_denominator", "CYN",
                              c["10G_delta_fraction_including_r"],
                              c["drug_delta_fraction_including_r"]))
    return pd.DataFrame(stats)


def project_manual_table(isum: pd.DataFrame, cohort: str, manifest: pd.DataFrame) -> pd.DataFrame:
    """Project included islet-summary rows to the legacy CYN_manual/GCG_manual schema."""
    required = {"islet", "fig4_id"}
    if not required.issubset(manifest.columns):
        raise SystemExit(f"{cohort} manifest lacks columns {sorted(required)}")
    if manifest["fig4_id"].duplicated().any() or manifest["islet"].duplicated().any():
        raise SystemExit(f"{cohort} manifest has duplicate islet/fig4_id keys")
    lut = dict(zip(manifest["fig4_id"], manifest["islet"]))

    inc = isum[(isum.drug == cohort) & isum.included].reset_index(drop=True)
    missing = sorted(set(inc["islet"]) - set(lut))
    if missing:
        raise SystemExit(f"{cohort} manifest has no Islet label for: {missing}")

    return pd.DataFrame({
        "islet": [lut[x] for x in inc["islet"]],
        "fig4_id": inc["islet"].to_numpy(),
        "mouse": inc["mouse"].to_numpy(),
        "10G_classifiable_n": inc["10G_classifiable_n"].to_numpy(),
        "drug_classifiable_n": inc["drug_classifiable_n"].to_numpy(),
        "10G_delta_fraction": inc["10G_delta_fraction"].to_numpy(),
        "drug_delta_fraction": inc["drug_delta_fraction"].to_numpy(),
        "change": inc["change"].to_numpy(),
    })


def build_all(manual_dir: Path, cohort_data_dir: Path) -> dict[str, pd.DataFrame]:
    """Build all eight derived tables in memory (nothing is written here)."""
    events = pd.read_csv(manual_dir / "wave_events.csv")
    identity = pd.read_csv(manual_dir / "site_identity.csv")

    scored = score_events(events, identity)
    cond = build_condition_table(scored)
    isum = build_islet_summary(cond)
    excluded = isum[~isum.included][
        ["drug", "mouse", "islet", "10G_classifiable_n",
         "drug_classifiable_n", "min_classifiable_n"]
    ].copy()
    msum = build_mouse_summary(isum)
    manifest = isum[
        ["drug", "mouse", "islet", "10G_classifiable_n", "drug_classifiable_n",
         "10G_round_n", "drug_round_n", "min_classifiable_n"]
    ].copy()
    stats = build_statistics(isum, msum)

    tables = {
        "fig4_scored_events.csv": scored,
        "fig4_islet_summary.csv": isum,
        "fig4_excluded_islets.csv": excluded,
        "fig4_mouse_summary.csv": msum,
        "fig4_sample_manifest.csv": manifest,
        "fig4_statistics.csv": stats,
    }
    for cohort in ("GCG", "CYN"):
        cohort_manifest = pd.read_csv(cohort_data_dir / cohort / "manifest.csv")
        tables[f"{cohort}_manual.csv"] = project_manual_table(isum, cohort, cohort_manifest)

    validate(tables, events)
    return tables


def validate(tables: dict[str, pd.DataFrame], events: pd.DataFrame) -> None:
    """Internal consistency checks for the frozen final cohort."""
    scored = tables["fig4_scored_events.csv"]
    isum = tables["fig4_islet_summary.csv"]
    excluded = tables["fig4_excluded_islets.csv"]
    msum = tables["fig4_mouse_summary.csv"]
    manifest = tables["fig4_sample_manifest.csv"]
    stats = tables["fig4_statistics.csv"]

    problems = []
    if len(events) != EXPECTED_EVENTS:
        problems.append(f"wave_events rows = {len(events)}, expected {EXPECTED_EVENTS}")
    if len(scored) != len(events):
        problems.append(f"scored rows = {len(scored)} != events {len(events)}")
    if list(scored["Index"]) != list(range(len(scored))):
        problems.append("scored Index is not 0..N-1")
    if len(isum) != EXPECTED_ISLETS:
        problems.append(f"islet summary rows = {len(isum)}, expected {EXPECTED_ISLETS}")
    inc_counts = isum.groupby("drug")["included"].sum().astype(int).to_dict()
    if inc_counts != EXPECTED_INCLUDED:
        problems.append(f"included counts = {inc_counts}, expected {EXPECTED_INCLUDED}")
    if len(excluded) != EXPECTED_EXCLUDED:
        problems.append(f"excluded rows = {len(excluded)}, expected {EXPECTED_EXCLUDED}")
    if len(manifest) != len(isum):
        problems.append(f"sample manifest rows = {len(manifest)} != islet summary {len(isum)}")
    if len(stats) != EXPECTED_STATS_ROWS:
        problems.append(f"statistics rows = {len(stats)}, expected {EXPECTED_STATS_ROWS}")
    for cohort, expected_n in EXPECTED_INCLUDED.items():
        proj = tables[f"{cohort}_manual.csv"]
        inc = isum[(isum.drug == cohort) & isum.included]
        if len(proj) != expected_n:
            problems.append(f"{cohort}_manual rows = {len(proj)}, expected {expected_n}")
        if list(proj["fig4_id"]) != list(inc["islet"]):
            problems.append(f"{cohort}_manual fig4_id order differs from included islet summary")
        if not proj["islet"].is_unique:
            problems.append(f"{cohort}_manual contains duplicate Islet labels")
    if problems:
        raise SystemExit("VALIDATION FAILED:\n - " + "\n - ".join(problems))


def table_bytes(df: pd.DataFrame) -> bytes:
    """Serialize a table exactly as it is written to disk."""
    return df.to_csv(index=False, lineterminator="\n").encode("utf-8")


def check_tables(tables: dict[str, pd.DataFrame], out_dir: Path) -> int:
    """Byte-compare regenerated tables with the files in out_dir; write nothing."""
    failures = []
    for name in TABLE_ORDER:
        data = table_bytes(tables[name])
        p = out_dir / name
        if not p.exists():
            print(f"MISSING {name} in {out_dir}")
            failures.append(name)
            continue
        current = p.read_bytes()
        ok = data == current
        print(f"{name}: rows={len(tables[name])} cols={len(tables[name].columns)} "
              f"sha256={hashlib.sha256(data).hexdigest()} match={ok}")
        if not ok:
            failures.append(name)
            cur_lines = current.decode("utf-8").splitlines()
            gen_lines = data.decode("utf-8").splitlines()
            print(f"  sizes: generated={len(data)} current={len(current)}; "
                  f"lines: generated={len(gen_lines)} current={len(cur_lines)}")
            for i, (a, b) in enumerate(zip(gen_lines, cur_lines), 1):
                if a != b:
                    print(f"  first differing line {i}:")
                    print(f"    generated: {a[:200]}")
                    print(f"    current  : {b[:200]}")
                    break
    if failures:
        print(f"FAILED: {len(failures)} table(s) do not match: {failures}")
        return 1
    print(f"All {len(TABLE_ORDER)} derived manual tables match byte-for-byte.")
    return 0


def write_tables(tables: dict[str, pd.DataFrame], out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    for name in TABLE_ORDER:
        (out_dir / name).write_bytes(table_bytes(tables[name]))
        print(f"wrote {name}: {len(tables[name])} rows, "
              f"sha256={hashlib.sha256(table_bytes(tables[name])).hexdigest()}")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path, default=MAN,
                    help="output directory (default: manual_labels/derived)")
    ap.add_argument("--check", action="store_true",
                    help="byte-compare regenerated tables with --out; write nothing")
    args = ap.parse_args(argv)

    tables = build_all(MAN, COHORT_DATA)
    isum = tables["fig4_islet_summary.csv"]
    print(f"scored events: {len(tables['fig4_scored_events.csv'])}; islets: {len(isum)}; "
          f"included: GCG={int(isum[isum.drug == 'GCG'].included.sum())}, "
          f"CYN={int(isum[isum.drug == 'CYN'].included.sum())}; "
          f"excluded: {len(tables['fig4_excluded_islets.csv'])}")

    if args.check:
        return check_tables(tables, args.out)
    write_tables(tables, args.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
