"""Verify and inventory local Task 07a evidence for portable repository exports."""

import argparse
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
REQUIRED = """
metadata.json interface_audit.json implementation_design.md acceptance_metrics.json
component_convention_checks.csv elastic_comparison.csv pure_shear_comparison.csv
mixed_loading_comparison.csv virgin_state_comparison.csv incremental_state_comparison.csv
thickness_constraint_checks.csv plastic_flow_checks.csv energy_dissipation_checks.csv
root_bracket_checks.csv root_iteration_statistics.csv tangent_fd_comparison.csv
tangent_schur_comparison.csv tangent_branch_coverage.csv covariance_checks.csv
three_component_subspace_comparison.csv parameter_sweep.csv response_contract_checks.csv
history_lifecycle_checks.csv native_history_contracts.csv invalid_input_checks.csv
native_timing_raw.csv native_timing_summary.csv summary.json build.log qualification.log
native_probe_build.log native_contracts.log native_timing.log fused_integration_disassembly.log
regression_stock.log regression_contact.log regression/stock/summary.json regression/contact/summary.json
deterministic_inputs.csv.gz worst_case_reproducers.json REPRODUCE.md git_status_initial.txt
git_status_final.txt baseline_source_hashes.json
""".split()


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def portable_hash(path):
    data = path.read_bytes()
    hashes = dict(bytes=len(data), raw_sha256=hashlib.sha256(data).hexdigest())
    if path.suffix != ".gz":
        canonical = data.replace(b"\r\n", b"\n")
        hashes["canonical_lf_sha256"] = hashlib.sha256(canonical).hexdigest()
    return hashes


def matches(path, expected):
    actual = portable_hash(path)
    field = "canonical_lf_sha256" if "canonical_lf_sha256" in expected else "raw_sha256"
    return actual[field] == expected[field]


def csv_rows(path):
    with path.open(newline="", encoding="utf-8") as file:
        return list(csv.DictReader(file))


def json_file(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def deterministic_inputs(out):
    names = ("elastic_comparison", "pure_shear_comparison", "mixed_loading_comparison",
             "virgin_state_comparison", "incremental_state_comparison", "root_bracket_checks",
             "parameter_comparison")
    coords = ("strain_xx", "strain_yy", "strain_xy", "strain_yz", "strain_xz")
    count = 0
    with (out / "deterministic_inputs.csv.gz").open("wb") as target:
        with gzip.GzipFile(filename="", mode="wb", fileobj=target, mtime=0) as compressed:
            with io.TextIOWrapper(compressed, encoding="utf-8", newline="") as stream:
                writer = csv.writer(stream, lineterminator="\n")
                writer.writerow(("table", "case", *coords))
                for name in names:
                    for row in csv_rows(out / f"{name}.csv"):
                        writer.writerow((name, row["case"], *(row[coord] for coord in coords)))
                        count += 1
    return count


def finalize(out):
    summary = json.loads((out / "summary.json").read_text())
    counts = summary["counts"]
    assert counts["nvirgin"] >= 20000 and counts["npaths"] * counts["nsteps"] >= 10000 and counts["nroots"] >= 50000
    assert summary["status"] == "PASS"
    for name in ("response_contract_checks", "native_history_contracts", "invalid_input_checks"):
        rows = csv_rows(out / f"{name}.csv")
        assert rows and all(row["status"] == "PASS" for row in rows), name
        summary["tables"][name] = dict(rows=len(rows), failed=0)
    assert len(csv_rows(out / "native_timing_raw.csv")) == 567
    assert len(csv_rows(out / "native_timing_summary.csv")) == 27
    for group in ("stock", "contact"):
        data = json.loads((out / f"regression/{group}/summary.json").read_text())
        assert data["status"] == "PASS" and data["comparisons"], group
        for item in data["executions"]:
            log = out / f"regression/{group}" / item["log"]
            lines = log.read_text(encoding="utf-8", errors="replace")
            assert f"Exit status: {item['expected']}, expected: {item['expected']}" in lines
        summary[f"{group}_regression"] = dict(executions=len(data["executions"]), comparisons=len(data["comparisons"]))
    summary["native_timing"] = dict(processes=3, repetitions_per_process=7, groups=27)
    summary["deterministic_input_rows"] = deterministic_inputs(out)
    summary["smooth_tangents"] = len(csv_rows(out / "smooth_tangent_acceptance.csv"))
    summary["yield_transition_rows"] = sum(row["classification"] == "yield_transition"
                                           for row in csv_rows(out / "tangent_branch_coverage.csv"))
    for name in ("virgin_state_comparison", "incremental_state_comparison"):
        rows = csv_rows(out / f"{name}.csv")
        worst = max(rows, key=lambda row: float(row["stress_error_MPa"]))
        summary[name] = dict(plastic=sum(int(row["plastic"]) for row in rows), worst_case=worst["case"],
                             maximum_absolute_MPa=float(worst["stress_error_MPa"]))
    baseline = json.loads((out / "baseline_source_hashes.json").read_text())
    for name in ("plane_stress_j2_projected_law.h", "plane_stress_j2_projected_law.cpp"):
        path = ROOT / "applications/ShellConstitutiveLawsApplication/custom_constitutive" / name
        committed = subprocess.check_output(["git", "show", f"HEAD:{path.relative_to(ROOT).as_posix()}"], cwd=ROOT)
        assert path.read_bytes().replace(b"\r\n", b"\n") == committed.replace(b"\r\n", b"\n"), name
        actual = digest(path)
        assert actual == baseline[name], name
        summary.setdefault("unchanged_three_component_source_sha256", {})[name] = actual
    assert not subprocess.check_output(["git", "diff", "--cached", "--name-only"], cwd=ROOT)
    status = subprocess.check_output(["git", "--no-optional-locks", "status", "--short", "--branch"], cwd=ROOT, text=True)
    (out / "git_status_final.txt").write_text(status, encoding="utf-8", newline="\n")
    summary["workspace_git_platform"] = sys.platform
    json_file(out / "summary.json", summary)

    metadata = json.loads((out / "metadata.json").read_text())
    metadata["deterministic_inputs"] = dict(file="deterministic_inputs.csv.gz",
                                            rows=summary["deterministic_input_rows"],
                                            sha256=digest(out / "deterministic_inputs.csv.gz"))
    json_file(out / "metadata.json", metadata)
    generated = sorted((out / "figures").glob("*.svg"))
    assert len(generated) == 7
    sections = {
        "figures": {p.relative_to(out).as_posix(): portable_hash(p) for p in generated},
        "commands": "python3 -m scripts.task07a.plot OUT",
        "build_outputs": "Staged ELF objects and temporary regression deck output follow REPRODUCE.md.",
    }
    json_file(out / "regenerable_output_manifest.json", sections)
    for name in REQUIRED:
        assert (out / name).is_file() and (out / name).stat().st_size > 0, name
    excluded = {"portable_evidence_manifest.json", "regenerable_output_manifest.json"}
    files = {path.relative_to(out).as_posix(): portable_hash(path) for path in sorted(out.rglob("*"))
             if path.is_file() and path.name not in excluded and "figures" not in path.relative_to(out).parts}
    for name in files:
        path = (out / name).resolve()
        if path.is_relative_to(ROOT):
            ignored = subprocess.run(["git", "check-ignore", "--no-index", "-q", path], cwd=ROOT).returncode
            assert ignored == 1, f"Required portable file is ignored: {name}"
    json_file(out / "portable_evidence_manifest.json", dict(required=list(REQUIRED), sha256=files))
    verify(out)


def verify(out):
    manifest = json.loads((out / "portable_evidence_manifest.json").read_text())
    assert set(REQUIRED) <= manifest["sha256"].keys()
    for name, expected in manifest["sha256"].items():
        assert matches(out / name, expected), name
    regenerated = json.loads((out / "regenerable_output_manifest.json").read_text())
    for name, expected in regenerated["figures"].items():
        assert matches(out / name, expected), name
    print(f"Verified {len(manifest['sha256'])} portable files and {len(regenerated['figures'])} figures")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("finalize", "verify"))
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    (finalize if args.action == "finalize" else verify)(args.out)


if __name__ == "__main__":
    main()
