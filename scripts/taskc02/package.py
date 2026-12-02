"""Verify the C02 gate statuses, archived executions and portable hashes."""
import argparse
from collections import Counter
import csv
import json
from pathlib import Path
import shlex

from scripts.task06a1.package import byte_hashes
from scripts.taskc01b.campaign import ROOT, json_file
from scripts.taskc01b.package import verify_hashes
from scripts.taskc02.run import DECKS, OUT, WORK

GATES = {
    "A": """geometry_checks orientation_covariance scale_checks friction_history_checks friction_work_diagnostics
          pointwise_tangent_checks native_tangent_checks tangent_branch_coverage mixed_active_state_checks
          virtual_work_checks history_ownership_checks""".split(),
    "B": """analytical_active_region_checks active_boundary_sweep quadrature_refinement pressure_moment_comparison
          frictional_quadrature_checks flexible_shell_quadrature flexible_shell_mesh_refinement
          flexible_shell_pressure_samples""".split(),
    "C": """failed_step_reproducer finalization_call_trace friction_commit_comparison opening_history_comparison
          material_commit_comparison combined_history_comparison fail_fast_success_controls fail_fast_failure_controls
          fresh_model_replay""".split(),
}
REQUIRED = {f"C02-{gate}/{name}.csv" for gate, tables in GATES.items() for name in tables}
REQUIRED.update(f"C02-{gate}/summary.json" for gate in GATES)
REQUIRED.update({
    "C02-A/geometry_inputs.json", "C02-C/lifecycle_audit.json", "C02-C/rollback_state_inventory.json",
    "metadata.json", "metadata_final.json", "acceptance_metrics.json", "baseline_regression.log",
    "final_regression.log", "gate_summary.json", "workspace_status_initial.txt", "workspace_status_final.txt",
    "execution_index.log", "REPRODUCE.md", "regenerable_output_manifest.json",
})
MANIFEST = "portable_evidence_manifest.json"
EXPECTED_FAILURES = {f"gate_C_{case}_guarded" for case in (
    "friction", "opening", "material_projected", "material_constrained", "combined_projected", "combined_constrained")}


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def report(out):
    events = []
    for file in sorted(out.glob("*_executions.json")):
        events.extend(read(file))
    counts = Counter(r["case"] for r in events)
    if not events or any(count != 1 for count in counts.values()):
        raise ValueError(f"Missing or duplicate execution records: {counts}")
    for event in events:
        log = (out / event["log"]).read_text(encoding="utf-8").splitlines()
        command = f"$ cd {shlex.quote(event['cwd'])} && {event['command']}"
        if log[0] != command or log[-1] != f"Exit status: {event['exit_status']}":
            raise ValueError(f"Log disagrees with execution record: {event['log']}")
    return events


def build_summary(out):
    events = report(out)
    failures = {r["case"]: r["exit_status"] for r in events if r["exit_status"] != 0}
    expected = {name: 2 for name in EXPECTED_FAILURES}
    extras = {name: status for name, status in failures.items() if expected.get(name) != status}
    missing_rejections = sorted(name for name, code in expected.items() if failures.get(name) != code)
    (out / "execution_index.log").write_text(
        "".join(f"{r['case']} exit={r['exit_status']} {r['log']}\n" for r in events), encoding="utf-8", newline="\n")
    profiles = [read(out / f) for f in ("metadata.json", "metadata_final.json")]
    mapped_unchanged = profiles[0]["mapped"] == profiles[1]["mapped"]
    areas = [read(out / f"{phase}_normal_{overlap}_overlap.json") for phase in ("baseline", "final")
             for overlap in ("full", "partial")]
    gates = {g: read(out / f"C02-{g}/summary.json") for g in GATES}
    base = {r["case"] for r in events if r["case"].startswith("baseline_")}
    final = {r["case"] for r in events if r["case"].startswith("final_")}
    baseline_ok = bool(base) and not any(n in failures for n in base) and all(r["status"] == "PASS" for r in areas[:2])
    final_ok = bool(final) and not any(n in failures for n in final) and all(r["status"] == "PASS" for r in areas[2:])
    ok = not extras and not missing_rejections and baseline_ok and final_ok and mapped_unchanged and all(
        g["status"] in ("PASS", "PASS WITH DOCUMENTED LIMITATIONS") for g in gates.values())
    json_file(out / "gate_summary.json", dict(task="C02", status="qualified_within_V1" if ok else "verification_incomplete",
        gate_status={k: v["status"] for k, v in gates.items()}, baseline_runs=len(base), final_regression_runs=len(final),
        baseline_status="PASS" if baseline_ok else "FAIL", final_regression_status="PASS" if final_ok else "FAIL",
        same_loaded_libraries=mapped_unchanged,
        g01d_dependency="C01b standalone translated-edge intermittence retained. C02 full and partial controls reproduced.",
        execution_count=len(events), expected_verification_failfast_exits=sorted(expected), unexpected_exits=extras,
        missing_expected_failfast_exits=missing_rejections, executions_log="execution_index.log"))
    if not ok:
        raise RuntimeError("C02 gate or execution-status failure. See gate_summary.json")


def files_below(base):
    return sorted(p for p in base.rglob("*") if p.is_file() and "__pycache__" not in p.parts)


def records(base, files):
    return {f.relative_to(base).as_posix(): byte_hashes(f) for f in files}


def package(out, work):
    build_summary(out)
    regen_files = [f for f in files_below(work) if f.name != "packaging_verify.log"
                   and (f.suffix in (".vtk", ".json", ".csv", ".mdpa") or f.name == "fixed_face_penalty")]
    json_file(out / "regenerable_output_manifest.json", dict(
        command_document="REPRODUCE.md", files_relative_to_work=records(work, regen_files)))
    evidence = records(out, [f for f in files_below(out) if f.name != MANIFEST])
    missing = REQUIRED - set(evidence)
    if missing:
        raise FileNotFoundError(f"Missing required evidence: {sorted(missing)}")
    inputs = [*files_below(DECKS), *files_below(ROOT / "scripts/taskc02"),
              *(ROOT / "docs" / p for p in ("contact_qualification_findings.md",
                                             "VERIFICATION_PLAN.md", "shell_contact_verification.md"))]
    json_file(out / MANIFEST, dict(evidence=evidence, repository_inputs=records(ROOT, inputs),
                                  required=sorted(REQUIRED), text_fallback="canonical LF SHA-256"))


def verify(out, work):
    manifest = read(out / MANIFEST)
    if REQUIRED-set(manifest["evidence"]):
        raise ValueError("The manifest does not nominate every required evidence file")
    verify_hashes(out, manifest["evidence"])
    verify_hashes(ROOT, manifest["repository_inputs"])
    if work:
        verify_hashes(work, read(out / "regenerable_output_manifest.json")["files_relative_to_work"], canonical=False)
    executions = report(out)
    print(f"Verified {len(manifest['evidence'])} evidence files, {len(manifest['repository_inputs'])} "
          f"repository inputs, {len(REQUIRED)} required files, and {len(executions)} process logs.")


def compare(original, fresh):
    results = {}
    for gate, tables in GATES.items():
        for name in tables:
            relative = f"C02-{gate}/{name}.csv"
            copies = []
            for folder in (original, fresh):
                with (folder / relative).open(encoding="utf-8", newline="") as stream:
                    copies.append(list(csv.DictReader(stream)))
            if copies[0] != copies[1]:
                raise ValueError(f"Different numerical rows in reproduction: {relative}")
            results[relative] = len(copies[0])
    profiles = [read(folder / "metadata.json")["mapped"] for folder in (original, fresh)]
    if profiles[0] != profiles[1]:
        raise ValueError("Reproduction mapped different libraries")
    json_file(original / "reproduction_comparison.json", dict(
        status="PASS", original=str(original), reproduction=str(fresh), library_fingerprints_match=True,
        identical_rows_by_table=results, identical_rows=sum(results.values()),
        fresh_executions=len(report(fresh))))
    print(f"Identical numerical rows across {len(results)} tables: {sum(results.values())}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("package", "verify", "compare"))
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--work", type=Path)
    parser.add_argument("--fresh", type=Path)
    args = parser.parse_args()
    if args.action == "package":
        package(args.out, args.work or WORK)
    elif args.action == "verify":
        verify(args.out, args.work)
    else:
        if args.fresh is None:
            parser.error("compare requires --fresh")
        compare(args.out, args.fresh)
