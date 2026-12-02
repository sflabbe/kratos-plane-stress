"""Verify the local section-design package and compare a fresh reproduction."""

import argparse
import csv
import json
from pathlib import Path
import subprocess
from xml.etree import ElementTree

from scripts.task07a.package import json_file, matches, portable_hash

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/five_component_section_design"
START_HEAD = "2382b1574fb36f6f95b6451b014195330ad86ca8"
REQUIRED = """
metadata.json shell_interface_audit.json reference_sources.md work_conjugacy_derivation.md
candidate_model_definitions.json acceptance_metrics.json elastic_shear_comparison.csv
shear_profile_normalization.csv analytical_pure_shear.csv pure_shear_histories.csv
direct_generalized_resultant_comparison.csv first_yield_comparison.csv plastic_capacity_comparison.csv
thickness_quadrature_refinement.csv stabilization_scale_comparison.csv mixed_loading_comparison.csv
zero_shear_subspace_comparison.csv section_tangent_comparison.csv tangent_branch_coverage.csv
section_energy_dissipation.csv element_interface_checks.csv model_selection_matrix.json
proposed_native_interface.md summary.json material.log elements.log figures.log
element_probe_build.log upstream_sources.log REPRODUCE.md git_status_initial.txt git_status_final.txt
reproduction_comparison.json
""".split()
FIGURES = """
shear_profiles pure_shear progressive_yield direct_and_generalized thickness_quadrature
stenberg_factor first_yield_vs_size capacity_vs_size mixed_plasticity section_tangent_coupling thin_plate_controls
""".split()
EXECUTION_LOGS = ("material.log", "elements.log", "figures.log", "element_probe_build.log")
HISTORICAL = (
    "applications", "examples", "verification", "tests", "bench",
    "results/five_component_qualification", "results/modern_shell_integration",
    "results/structural_benchmarks", "results/contact_qualification",
)


def git(*args):
    return subprocess.check_output(["git", "--no-optional-locks", *args], cwd=ROOT, text=True).strip()


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def count(path):
    with path.open(newline="", encoding="utf-8") as file:
        return sum(1 for _ in csv.DictReader(file))


def inventories(out):
    tables, data = {}, {}
    for campaign in ("material", "elements"):
        summary = read(out / f"{campaign}_summary.json")
        assert summary["status"] == "PASS"
        assert summary["checks"] and all(item["failed"] == 0 for item in summary["checks"].values())
        for name, rows in summary["tables"].items():
            path = out / f"{name}.csv"
            assert count(path) == rows and rows > 0, name
            tables[path.name] = rows
        data[campaign] = summary
    return tables, data


def compare_replay(original, replay):
    tables, _ = inventories(original)
    repeat_tables, _ = inventories(replay)
    assert tables == repeat_tables
    files = [*tables, *(f"figures/{name}.svg" for name in FIGURES), "upstream_sources.log",
             "material_summary.json", "elements_summary.json"]
    for relative in files:
        assert matches(replay / relative, portable_hash(original / relative)), relative
    for name in EXECUTION_LOGS:
        assert "Exit status: 0" in (replay / name).read_text(encoding="utf-8"), name
    for environment in ("metadata.json", "element_environment.json"):
        a = read(original / environment)["loaded_libraries"]
        b = read(replay / environment)["loaded_libraries"]
        assert {k: v["sha256"] for k, v in a.items()} == {k: v["sha256"] for k, v in b.items()}, environment
    info = dict(status="PASS", tables_identical=len(tables), data_rows_identical=sum(tables.values()),
                figures_identical=len(FIGURES), source_hashes_identical=True,
                loaded_library_hashes_identical=True, comparison="canonical LF SHA-256",
                exact_command=f"bash scripts/task07ba/reproduce.sh {replay.relative_to(ROOT).as_posix()}"
                if replay.is_relative_to(ROOT) else f"bash scripts/task07ba/reproduce.sh '{replay}'")
    json_file(original / "reproduction_comparison.json", info)
    return info


def snapshot_source_status(out):
    assert git("rev-parse", "HEAD") == START_HEAD
    assert git("diff", "--cached", "--name-only") == ""
    assert git("diff", "--name-only", "HEAD", "--", *HISTORICAL) == ""
    assert git("ls-files", "--others", "--exclude-standard", "--", *HISTORICAL) == ""
    (out / "git_status_final.txt").write_text(git("status", "--short", "--branch") + "\n",
                                             encoding="utf-8", newline="\n")


def finalize(out):
    snapshot_source_status(out)
    tables, data = inventories(out)
    repeat = read(out / "reproduction_comparison.json")
    assert repeat["status"] == "PASS" and repeat["tables_identical"] == len(tables)
    with (out / "tangent_branch_coverage.csv").open(newline="", encoding="utf-8") as file:
        branch_rows = list(csv.DictReader(file))
    assert len({(r["model"], r["case"]) for r in branch_rows}) == 33
    assert all(r["accepted"] == "True" for r in branch_rows)
    assert len(branch_rows) == 33 * 9 * 4
    for name in EXECUTION_LOGS:
        assert "Exit status: 0" in (out / name).read_text(encoding="utf-8"), name
    source_files = {}
    for line in (out / "upstream_sources.log").read_text(encoding="utf-8").splitlines():
        sha, relative = line.split(maxsplit=1)
        assert len(sha) == 64 and len(relative) > 0
        source_files[relative] = sha
    assert len(source_files) >= 20
    checks = data["material"]["checks"] | data["elements"]["checks"]
    summary = dict(
        status="PASS", task="07b-A", recommendation="P/S3; continuous normalization; 17-point odd Simpson default; linear MITC4 first",
        baseline="S", optional_verification_control="U/S3",
        native_shear_order=dict(MITC4=["YZ", "XZ"], CSDSG3=["XZ", "YZ"]),
        table_rows=tables, total_numerical_rows=sum(tables.values()), figures=len(FIGURES),
        checks_executed=sum(item["count"] for item in checks.values()), checks_failed=0,
        maximum_errors={k: checks[k]["maximum_error"] for k in (
            "native_layer_stress", "native_section_tangent", "oracle_central_fd", "central_fd_block_bs",
            "virtual_work", "BE_endpoint_work_identity", "synthetic_assembly_and_schur", "synthetic_residual_fd")},
        fixed_history_fd=dict(model_case_pairs=33, independent_columns=8, mixed_directions=1,
                              sizes=4, branch_preserved=len(branch_rows)),
        limitations=[
            "P is a fixed assumed strain shape. Local 3D stress-divergence equilibrium is unverified.",
            "S has no direct material shear stress integral.",
            "CSDSG3 plate locking is material to S3 eligibility. A guarded shear permutation is also required.",
            "MITC4 nonlinear EAS conditioning and residual linearization, drilling, and coupled corotational structural response await qualification.",
            "The proposed production wrapper, committed state restart and global solver transactions were outside the design campaign."
        ],
        baseline_repository_head=START_HEAD, production_source_changed=False, historical_evidence_changed=False,
        staged_files=0, commits_created=0, next_gate="07b-B pending owner review; 07b-C pending 07b-B")
    json_file(out / "summary.json", summary)
    fig_files = {}
    for name in FIGURES:
        relative = f"figures/{name}.svg"
        path = out / relative
        assert ElementTree.parse(path).getroot().tag.endswith("svg"), path
        fig_files[relative] = portable_hash(path)
    json_file(out / "regenerable_output_manifest.json", dict(
        files=fig_files, command="python3 -m scripts.task07ba.plot OUT", exports="Local portable SVGs"))
    names = set(REQUIRED) | set(tables) | {"material_summary.json", "elements_summary.json", "element_environment.json"}
    for name in names:
        assert (out / name).is_file() and (out / name).stat().st_size > 0, name
    script_inputs = [p for p in (ROOT / "scripts/task07ba").iterdir() if p.is_file()]
    dependencies = [ROOT / path for path in (
        "scripts/task07a/environment.sh", "scripts/task07a/qualify.py", "scripts/task07a/package.py",
        "scripts/task07a/build.py", "scripts/task06a/kratos_section.py", "scripts/task06a/element_harness.py",
        "scripts/task06b/plot.py", "tests/common.py", "verification/five_component_reference.py",
        "results/five_component_qualification/metadata.json", "results/structural_benchmarks/mesh_refinement.csv",
        "results/structural_benchmarks/combined_membrane_bending.csv", "docs/five_component_section_design_findings.md",
        "docs/VERIFICATION_PLAN.md", ".gitignore")]
    json_file(out / "portable_evidence_manifest.json", dict(
        files={name: portable_hash(out / name) for name in sorted(names | {"regenerable_output_manifest.json"})},
        repository_inputs={p.relative_to(ROOT).as_posix(): portable_hash(p)
                           for p in sorted(script_inputs + dependencies)},
        workspace_document={"WORK_PLAN.md": portable_hash(ROOT / "WORK_PLAN.md"), "git_ignored": True}
        if (ROOT / "WORK_PLAN.md").exists() else {},
        pinned_upstream_sha256=source_files,
        command="python -m scripts.task07ba.package verify OUT"))


def verify(out):
    manifest = read(out / "portable_evidence_manifest.json")
    generated = read(out / "regenerable_output_manifest.json")
    tables, _ = inventories(out)
    assert set(REQUIRED) | set(tables) <= manifest["files"].keys()
    assert {f"figures/{name}.svg" for name in FIGURES} == generated["files"].keys()
    assert read(out / "summary.json")["total_numerical_rows"] == sum(tables.values())
    for base, files in ((out, manifest["files"]), (ROOT, manifest["repository_inputs"]), (out, generated["files"])):
        for name, expected in files.items():
            assert matches(base / name, expected), name
    workspace_plan = ROOT / "WORK_PLAN.md"
    expected_plan = manifest.get("workspace_document", {}).get(workspace_plan.name)
    if expected_plan and workspace_plan.exists():
        assert matches(workspace_plan, expected_plan), workspace_plan
    print(f"PASS: {len(tables)} tables, {sum(tables.values())} rows and {len(generated['files'])} figures")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("finalize", "verify", "compare"))
    parser.add_argument("out", type=Path, nargs="?", default=OUT)
    parser.add_argument("replay", type=Path, nargs="?")
    args = parser.parse_args()
    if args.action == "compare":
        print(compare_replay(args.out.resolve(), args.replay.resolve()))
    elif args.action == "finalize":
        finalize(args.out)
        verify(args.out)
    else:
        verify(args.out)


if __name__ == "__main__":
    main()
