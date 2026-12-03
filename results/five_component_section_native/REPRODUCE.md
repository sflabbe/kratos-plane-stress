# Reproducing the Task 07b-B evidence

All commands run in the Debian WSL environment against the pinned source and the
incrementally staged application library. Nothing here modifies Git state and no
historical evidence is regenerated in place.

## Environment

```bash
source scripts/task07bb/environment.sh
```

The script pins `KRATOS_SOURCE` to `/home/sebastian/task03a-kratos-v10.4.3/Kratos`
(revision `96bad120e292818e24589cb5edc5a1237c89c550`), `KRATOS_INSTALL` to the
stock install, `TASK07BB_STAGE` to `/tmp/kratos-task07bb-stage`, and fixes
`OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=MKL_NUM_THREADS=1`.

## Build the staged application

```bash
python3 scripts/task07bb/build.py            # incremental object build
python3 scripts/task07bb/build.py --link     # stage the shared library
```

The build log and the resulting library hashes are archived in `logs/` and in
`metadata.json`.

## Verify the installation and the registration

```bash
python3 scripts/task07bb/install_check.py   # writes logs/regression/native_install.log
```

## Section campaign

```bash
python3 scripts/task07bb/campaign.py all results/five_component_section_native
```

Each sub-campaign writes its CSV tables, `campaign_<name>.json` and a log in
`logs/`. Every native quantity comes from the registered section law; the two
independent references never call the production section assembly.

## Verification-only probe

```bash
python3 scripts/task07bb/probe.py results/five_component_section_native
```

Compiles and runs `bench/task07bb_atomic_probe.cpp` against the staged libraries
and writes `atomic_commit_checks.csv`, `atomic_failure_injection_checks.csv` and
`native_call_counts.csv`.

## Serialization round trip

```bash
python3 scripts/task07bb/serialization.py results/five_component_section_native
```

## Canonical MITC4 examples

```bash
python3 scripts/task07bb/examples.py results/five_component_section_native
```

Regenerates and runs the E01–E05 decks under
`examples/structural_mechanics/five_component_section_validation/`. Per-run logs
are archived in `logs/`.

## Timing

```bash
python3 scripts/task07bb/timing.py results/five_component_section_native
```

## Regression

```bash
python3 scripts/task07bb/regression.py results/five_component_section_native
```

The driver reuses `scripts/task07a/regression.py` unchanged for the `stock`,
`structural` and `contact` groups, records protected-source byte identity and
library fingerprints, and refuses to run if a protected source differs from the
committed revision.

## Packaging

```bash
python3 -m scripts.task07bb.package results/five_component_section_native
python3 -m scripts.task07bb.portable export results/five_component_section_native \
  --repository . --archive .build/task07bb-portable.zip
```

Regenerates `metadata.json`, `summary.json`, `figures/*.svg`,
`portable_manifest.json` and `regenerable_manifest.json`. Close all campaign
logs before packaging. The manifest includes raw SHA-256 and canonical LF
SHA-256 for text, and raw SHA-256 for binaries. Packaging and verification
logs are external to the hash list. The local export selects tracked and
eligible untracked files, then checks the exact bytes in a fresh extraction.
Use a separate output directory to reproduce numerical campaigns and timing.

## Notes

- `scripts.check_native_install` (the earlier task driver) is not reused because
  it requires every module to resolve inside the stock prefix, which the staged
  application library deliberately does not do.
- Timing rows characterise computational cost of two different transverse-shear
  models; they are not a like-for-like physical speedup.
