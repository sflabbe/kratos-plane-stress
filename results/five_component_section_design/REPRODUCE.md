# Reproduce Task 07b-A locally

Use the existing pinned Kratos v10.4.3 Release installation at `96bad120e292818e24589cb5edc5a1237c89c550` in Debian WSL, with the qualified Task 07a staging module. The material and element campaigns assert the loaded stock Core hash and Task 07a library fingerprints. Use the existing Python 3.13, NumPy, GCC 13 and headers from the pinned checkout. Override `KRATOS_SOURCE`, `KRATOS_INSTALL` or `TASK07A_STAGE` before sourcing the environment if the matching installation is in a different directory. Only the test-only affine probe is compiled. The Kratos libraries and production sources are used as supplied.

From the repository root in Debian WSL, choose a fresh output directory to avoid overwriting the archived evidence.

```bash
bash scripts/task07ba/reproduce.sh .build/task07ba/reproduction-fresh
```

The script records the pinned source hashes, runs both campaigns, compiles the affine observer against the installed Core, and generates the SVGs. It records exact subcommands, working directories and exit statuses. The Python targets and point histories are in `scripts/task07ba/section.py` and `scripts/task07ba/shear.py`. The P01-like plate is generated in memory by `scripts/task07ba/elements.py` using the stated mesh, support and sine loading. No external decks or generated solver mesh files are required. The observer binary and source snapshots are regenerated under `.build/task07ba`; the archived upstream fingerprint list contains only paths and hashes.

From the root in Windows PowerShell, verify the checked evidence without writing it.

```powershell
python -m scripts.task07ba.package verify results/five_component_section_design
```

For comparison during a fresh local campaign, the following commands compare the numerical CSVs, figures, loaded libraries and the source audit, record the comparison, and then update package fingerprints and final Git status.

```powershell
python -m scripts.task07ba.package compare results/five_component_section_design .build/task07ba/reproduction-fresh
python -m scripts.task07ba.package finalize results/five_component_section_design
python -m scripts.task07ba.package verify results/five_component_section_design
```

Use `compare` and `finalize` only when intentionally regenerating the local package. SHA-256 verification uses canonical LF for text and preserves raw hashes for inventory. Runtime logs differ in working paths when the output directory changes. Exact numerical replay is recorded independently of those paths. The original workspace snapshots are from Windows Git and record the clean start and the unstaged final state.
