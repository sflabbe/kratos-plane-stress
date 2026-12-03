"""Check original Task 07b-B evidence and redo only its portable manifest."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess

from scripts.task07bb.portable import export, seal, write

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/five_component_section_native"
ARCHIVED_ORIGINALS = ROOT / "results/five_component_element_qualification/baseline_archive"
KNOWN_CIRCULAR = {"portable_manifest.json", "logs/package.log"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("archive", type=Path)
    args = parser.parse_args()
    historical = args.out / "baseline_archive"
    historical.mkdir(exist_ok=True)
    for name in ("portable_manifest.json", "regenerable_manifest.json"):
        snapshot = historical / name.replace("manifest.json", "manifest_07bb.json")
        if not snapshot.exists():
            original = ARCHIVED_ORIGINALS / snapshot.name
            shutil.copyfile(original if original.exists() else BASE / name, snapshot)
    reproduction_copy = historical / "REPRODUCE_07bb.md"
    if not reproduction_copy.exists():
        original = ARCHIVED_ORIGINALS / reproduction_copy.name
        if original.exists():
            shutil.copyfile(original, reproduction_copy)
        else:
            reproduction_copy.write_bytes(subprocess.check_output([
                "git", "cat-file", "blob", f"HEAD:{(BASE / 'REPRODUCE.md').relative_to(ROOT).as_posix()}"
            ], cwd=ROOT))
    original_reproduction = reproduction_copy.read_bytes()
    original = json.loads((historical / "portable_manifest_07bb.json").read_text())
    matched, mismatched, absent = [], [], []
    for name, entry in original["files"].items():
        if not (BASE / name).is_file():
            absent.append(name)
            continue
        if name == "REPRODUCE.md":
            data = original_reproduction
        elif name in ("portable_manifest.json", "regenerable_manifest.json"):
            data = (historical / name.replace("manifest.json", "manifest_07bb.json")).read_bytes()
        else:
            data = (BASE / name).read_bytes()
        if entry["normalisation"] == "lf":
            data = data.replace(b"\r\n", b"\n")
        matches = hashlib.sha256(data).hexdigest() == entry["sha256"]
        (matched if matches else mismatched).append(name)
    edited = {"REPRODUCE.md"}
    if set(mismatched) != KNOWN_CIRCULAR or absent:
        raise RuntimeError(f"Unexpected historical discrepancy: {mismatched}; missing {absent}")
    with (BASE / "thickness_quadrature_refinement.csv").open(newline="", encoding="utf-8") as file:
        quadrature = list(csv.DictReader(file))
    count = seal(BASE)
    export(BASE, args.archive.resolve(), ROOT)
    eligible = [name for name in matched if name.endswith(".csv")]
    write(args.out / "baseline_evidence_closure.json", {
        "status": "PASS", "historical_manifest_entries": original["count"],
        "historical_matched": matched, "historical_mismatched": mismatched,
        "known_self_or_open_log": sorted(KNOWN_CIRCULAR), "historical_absent": absent,
        "documentation_revised": sorted(edited), "original_verified_csv_files": eligible,
        "regenerated_numerical_evidence": [], "portable_verified_entries": count,
        "reference_257_point_differences_at_17": [row for row in quadrature if row["points"] == "17"],
        "same_order_error_source": "campaign_refinement.json",
    })
    print(f"Validated {len(eligible)} original CSVs. No numerical campaign replayed for recovery.")


if __name__ == "__main__":
    main()
