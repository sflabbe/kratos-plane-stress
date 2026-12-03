# Reproduce 07b-C1.1-A

Run from the repository root in Debian WSL. The scripts use the existing pinned v10.4.3 Release checkout, stock Core and qualified 07b-B stage. The verification observer is compiled in an ignored scratch directory. The contact guard regression explicitly selects its original C02-C A+B2 interposer in a separate process. No production library build is required.

```bash
set -euo pipefail
out=results/mitc4_consistency_audit
scratch=.build/task07bc1a
mkdir -p "$out" "$scratch"
bash scripts/task07bc1a/run_native.sh "$out" "$scratch/native"
bash scripts/task07bc1a/run_replicas.sh "$out"
bash scripts/task07bc1a/run_lifecycle.sh "$out" "$scratch/contact_guard"
```

The native driver runs the five named solver controls in independent Python processes, plus S05, D04, the four native inverse fixtures, synchronized P05 and bounded material/section regressions. Its logs contain the complete command/arguments, native output and exit status. Expected rejected solver increments are captured as observations. The C02-C material guard exits 2 after seven prior accepted increments. It uses the retained deterministic example deck under `examples/contact_structural_mechanics/contact_qualification/c_material_projected`. The archived C1 inputs are copied by the collator. The independent replica input file records actual coordinates by archive fixture and trial/prefix vectors, rank sequence and imposed drilling amplitude.

Retrieve the public sources into ignored scratch storage using Python with HTTPS access. The revision constants identify this audit and make a replay independent of later movement of public branches. Current tag/branch discovery was done using read-only `git ls-remote --symref` and GitHub's latest-release API.

```bash
python3 scripts/task07bc1a/fetch_sources.py "$scratch/sources" "$out" --date 2026-12-03
bash scripts/task07bc1a/verify_checkout.sh "$out"
python3 -m scripts.task07bc1a.collect "$out" "$scratch/native" "$scratch/sources"
```

Run the seal after the audit documents, data, and logs have stopped changing. The verifier constructs a local ZIP from eligible workspace files, independently extracts it, tests CRCs, and checks raw and applicable LF-normalized hashes against the manifest. The seal and verification logs live outside the hash cycle.

```bash
python3 -m scripts.task07bb.portable seal "$out" > "$scratch/packaging.log"
python3 -m scripts.task07bb.portable export "$out" --repository . --archive "$scratch/mitc4_consistency_audit.zip" >> "$scratch/packaging.log"
python3 -m scripts.task07bb.portable verify "$out" >> "$scratch/packaging.log"
git --no-optional-locks status --short --branch
```

The evidence archive contains source inventories and mathematical results. The external source snapshots remain under the ignored scratch directory. The verification scripts are tracked by path in the working tree and reuse the C1 and 07b-B modules. Keep those project sources with the evidence to replay the experiment. No external solver installation was made.
