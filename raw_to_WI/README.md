# `raw_to_WI/` — automatic wave-origin extraction and smoke test

This folder contains the wave-origin extraction scripts, the 58-islet manifest,
the expected-output hash table, and the downstream bridge. The bundled
`rerun_WIs_smoke/` directory holds the three-islet smoke outputs (GCG
`Islet_1_1`, CYN `Islet_4_2`, ablation `Islet_1_1`).

## Verify the bundled smoke outputs

From the package root:

```bash
python raw_to_WI/compare_WIs.py --smoke --expected-only
```

This compares the six main wave-origin files in `rerun_WIs_smoke/` with
`raw_to_WI/expected_WI_sha256.csv` (read-only check). Expected result:
`PASS: 6 main WI file(s) verified.`

## Regenerate the smoke outputs

The extraction step requires the raw/segmented input data and Mathematica
13.2.1. A full input tree is not shipped here. When the inputs are available,
run from the package root:

```powershell
powershell -ExecutionPolicy Bypass -File raw_to_WI/run_WI_extraction.ps1 -Smoke
python raw_to_WI/compare_WIs.py --smoke
```

`-DryRun` validates the manifest and selected input paths without launching
Mathematica. The script writes logs and outputs under `rerun_WIs_smoke/`.

## Downstream bridge

```bash
python raw_to_WI/build_downstream_wis.py --smoke --verify
```

`--smoke --verify` checks the raw-to-downstream bridge read-only without
writing target files. See `raw_to_WI/build_downstream_wis.py --help` and
`raw_to_WI/compare_WIs.py --help` for the full options.
