# `manual_labels/`

This folder is the single source for the manual wave-origin annotations used by
the Figure 1, Figure 2 and Figure 4 statistics, and for the tables converted
from them.

- `source/` — original manual annotation files grouped by figure:
  - `Figure_1/`: `Figure_1_mannually_labelled.xlsx` (112 labelled waves) and
    `mannual_check_avi.nb` (the author check notebook for the same list).
  - `Figure_3/`: `manual_scoring_detail.nb`, `double_check_detail.nb`,
    `Islet_1_1 counting.nb` (Figure 3B), `laser_ablation_original.xlsx`, the
    two manual-annotation PowerPoint files, and `Figure_3_mannually_labelled.xlsx`.
  - `Figure_4/`: `Figure_4_GCG_mannually_labelled.xlsx`,
    `Figure_4_CYN_mannually_labelled.xlsx`, `GCG_statistics_final.nb`,
    `CYN_statistics_final.nb`, `GCG_visual_annotations_final.pdf`,
    `CYN_visual_annotations_final.pdf`, and `Islet_1_3.nb` (Figure 4D labels).
- `derived/` — machine-readable tables converted from the manual labels that
  feed the statistical code:
  - `wave_events.csv`, `site_identity.csv` — canonical manual wave-origin table
    from the Figure 4 notebooks (3,502 events, 212 sites, 40 islets).
  - `CYN_manual.csv`, `GCG_manual.csv`, `fig4_excluded_islets.csv`,
    `fig4_islet_summary.csv`, `fig4_mouse_summary.csv`,
    `fig4_sample_manifest.csv`, `fig4_scored_events.csv`,
    `fig4_statistics.csv` — Figure 4 manual summaries.
  - `fig1_baseline_wave_events.xlsx`, `fig1_site_identity.xlsx`,
    `Fig1B_WIS_counts.csv`, `FigS1C_WIS_frequencies.csv` — Figure 1 tables
    derived from the manual labels.
  - `ablation_reanalysis_source.csv` — Figure 3 manual scoring table converted
    from `manual_scoring_detail.nb` and `laser_ablation_original.xlsx`.
  - `fig4D_manual_origin_labels.csv` — Figure 4D labels converted from
    `Islet_1_3.nb`.
- `code/` — conversion scripts:
  - `build_fig4_inputs.py`: `source/Figure_4/{GCG,CYN}_statistics_final.nb`
    -> `derived/wave_events.csv` and `derived/site_identity.csv`.
  - `build_fig4_manual_summaries.py`: `derived/{wave_events,site_identity}.csv`
    + `Figure_4/data/4E_4F_S9_S10_S11/data/{GCG,CYN}/manifest.csv`
    -> the eight Figure 4 manual summary tables in `derived/`.

## Run

From the package root:

```bash
python manual_labels/code/build_fig4_inputs.py
python manual_labels/code/build_fig4_manual_summaries.py
python manual_labels/code/build_fig4_manual_summaries.py --check
```

`--check` compares the regenerated tables with the copies in `derived/` without
writing. The Figure 1 tables are supplied as starting inputs (there is no
input-rebuilding step in this minimal package). The Figure 3 and Figure 4D
conversions are implemented in the corresponding figure code and documented in
their READMEs.

The figure scripts read the tables in `derived/` directly; there are no
additional copies elsewhere in the package.
