"""Compare fresh native runs with C1 and collate source and numerical evidence."""

import argparse
import csv
import json
import math
import shutil
import subprocess
from pathlib import Path

from scripts.task07bb.portable import TEXT_SUFFIXES, digests, write

ARCHIVE = Path("results/five_component_element_qualification")
CASES = ("S01_elastic", "S01_plain", "S01_legacy",
         "S03_coupled_bending_shear", "S03_subdivided", "S05_fail_fast")
TEXT_SUFFIXES.update({".cpp", ".h", ".hpp"})


def rows(path):
    with path.open(newline="", encoding="utf-8-sig") as file:
        return list(csv.DictReader(file))


def table(path, data):
    keys = list(dict.fromkeys(key for row in data for key in row))
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, keys, lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def git(*args):
    return subprocess.check_output(["git", "--no-optional-locks", *args], text=True, encoding="utf-8").splitlines()


def copy(source, dest):
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(source, dest)


def baseline(out, work):
    evidence = []

    def compare(gate, case, metric, recorded, actual, *, relative=2e-8, absolute=5e-12):
        numerical = isinstance(recorded, float)
        match = (math.isclose(recorded, actual, rel_tol=relative, abs_tol=absolute)
                 if numerical else recorded == actual)
        evidence.append(dict(reproducer=gate, case=case, metric=metric, archived=recorded,
                             fresh=actual, absolute_delta=abs(actual-recorded) if numerical else "",
                             relative_tolerance=relative if numerical else "",
                             absolute_tolerance=absolute if numerical else "",
                             status="REPRODUCED" if match else "DIFFERS"))

    def compare_fields(gate, case, fields, old, new):
        for field in fields:
            before, after = old.get(field, ""), new.get(field, "")
            if before and after:
                try:
                    before, after = float(before), float(after)
                except ValueError:
                    pass
                compare(gate, case, field, before, after)
            elif before or after:
                compare(gate, case, field, before, after)

    archived_cases = {r["case"]: r for r in rows(ARCHIVE/"free_dof_solver_controls.csv")}
    archived_newton = {(r["case"], r["iteration"]): r
                       for r in rows(ARCHIVE/"global_newton_history.csv") if r["step"] == "1"}
    archived_inputs = {(r["case"], r["step"]): r for r in rows(ARCHIVE/"solver_inputs.csv")}
    for case in CASES:
        gate = "R01" if case.startswith("S01") else "R04" if case.startswith("S03") else "regression"
        case_dir = work/case
        fresh = rows(case_dir/"free_dof_solver_controls.csv")[0]
        compare_fields(gate, case, ("step", "solver_accepted", "accepted_finalizations",
                                    "total_iterations", "guarded_failure", "enhanced_residual",
                                    "scaled_enhanced_residual", "equilibrated_strain_commit_difference"),
                       archived_cases[case], fresh)
        for row in rows(case_dir/"global_newton_history.csv"):
            compare_fields(gate, f"{case}/iteration_{row['iteration']}",
                           ("criterion_converged", "residual_solver_l2",
                            "translation_increment", "rotation_increment"),
                           archived_newton[case, row["iteration"]], row)
        for row in rows(case_dir/"solver_inputs.csv"):
            before = archived_inputs[case, row["step"]]
            for name in ("nodal_target", "prescribed_components", "load_vector", "starting_target"):
                max_error = max(abs(a-b) for a, b in zip(json.loads(before[name]), json.loads(row[name]), strict=True))
                compare(gate, case, f"{name}_max_absolute_error", 0., max_error)
            compare(gate, case, "free_dofs", before["free_dofs"], row["free_dofs"])
            compare(gate, case, "drilling_factor", before["drilling_factor"], row["drilling_factor"])
        for path in case_dir.iterdir():
            if path.is_file():
                copy(path, out/"native"/case/path.name)
    for filename, fields in (
        ("drilling_full_derivative_checks.csv", ("complete_relative_error", "normal_rotation_rows_error")),
        ("drilling_missing_term_comparison.csv", ("scaled_missing_norm", "scaled_predicted_omission",
                                                  "unexplained_relative")),
        ("drilling_native_fd.csv", ("native_vs_reference_error", "full_native_missing_term")),
    ):
        recorded = {r["step"]: r for r in rows(ARCHIVE/filename) if r["case"] == "D04"}
        fresh = rows(work/"D04"/filename)
        for row in fresh:
            if row["case"] == "D04":
                compare_fields("R02", f"D04/h={row['step']}", fields, recorded[row["step"]], row)
    reference = {float(r["offset"]): r for r in rows(ARCHIVE/"enhanced_near_singularity.csv")}
    native = {float(r["offset"]): r for r in rows(ARCHIVE/"enhanced_near_singular_native.csv")}
    for row in rows(work/"rank/enhanced_near_singular_native.csv"):
        offset = float(row["offset"])
        compare_fields("R03", f"native offset={offset:g}", (
            "reference_rank", "finite", "native_inverse_norm", "native_inverse_residual",
            "native_enhanced_residual", "native_schur_norm"), native[offset], row)
        compare("R03", f"native offset={offset:g}", "status", native[offset]["status"], row["status"])
    for row in rows(out/"enhanced_rank_diagnostics.csv"):
        if row["fixture"].startswith("offset_"):
            offset = float(row["fixture"].removeprefix("offset_"))
            for name in ("sigma_min", "rank"):
                compare("R03", f"reference offset={offset:g}", name,
                        float(reference[offset][name]), float(row[name]))
            compare("R03", f"reference offset={offset:g}", "residual", float(reference[offset]["residual"]),
                    float(row["enhanced_residual"]))
    for group in ("D04", "rank", "P05"):
        for path in (work/group).iterdir():
            if path.is_file():
                copy(path, out/"native"/group/path.name)
    for group, names in {
        "section": ("campaign_tangent.json", "section_tangent_comparison.csv",
                    "atomic_commit_checks.csv", "atomic_failure_injection_checks.csv"),
        "material": ("summary.json", "metadata.json", "smooth_tangent_acceptance.csv"),
    }.items():
        for name in names:
            copy(work/group/name, out/"native"/group/name)
    table(out/"baseline_reproduction.csv", evidence)
    return evidence


def sources(out, scratch):
    inv = read(out/"kratos_revision_inventory.json")
    peer = read(out/"opensees_source_inventory.json")
    for revision in [*inv, peer]:
        for entry in revision["files"]:
            entry["canonical_lf_sha256"] = digests(scratch/revision["label"]/entry["path"]).get(
                "canonical_lf_sha256", entry["sha256"])
    latest = read(scratch/"kratos_latest_release.json")
    for revision in inv:
        revision["role"] = {"v10.4.3": "pinned native", "v10.4.4": "latest public release",
                            "kratos-master": "public default branch"}[revision["label"]]
        revision["latest_release_check"] = latest
    peer["repository_metadata"] = read(scratch/"OpenSees_repository.json")
    write(out/"kratos_revision_inventory.json", inv)
    write(out/"opensees_source_inventory.json", peer)
    files = [{item["path"]: item for item in rev["files"]} for rev in inv]
    comparison = []
    for path in sorted(set().union(*files)):
        base = files[0].get(path)
        for i, rev in enumerate(inv):
            entry = files[i].get(path)
            status = ("ABSENT" if entry is None else "BASELINE" if i == 0 else
                      "ADDED" if base is None else "IDENTICAL" if entry["git_blob"] == base["git_blob"]
                      else "CHANGED")
            comparison.append(dict(revision=rev["label"], source_path=path, status=status,
                                   sha256=entry["sha256"] if entry else "", url=entry["url"] if entry else ""))
    table(out/"kratos_source_comparison.csv", comparison)
    changes = [
        ("EAS state/interpolation", "same five modes and callbacks", "same five modes and callbacks",
         "S01 double-counting mechanism persists at source level"),
        ("Drilling", "same trial coefficient and frozen derivative", "same trial coefficient and frozen derivative",
         "D04 missing coefficient derivative persists at source level"),
        ("Enhanced inversion", "dynamic uBLAS copy then explicit inverse", "same v10.4.4 path",
         "Unchecked LU status and unguarded substitution persist"),
        ("Distorted Newton", "same ordering and EAS/drilling mechanisms", "resize flag on stored DOF snapshot",
         "Cause unresolved, no inference of numerical equivalence"),
    ]
    table(out/"kratos_reproducer_matrix.csv", [
        dict(issue=what, pinned_native="EXECUTED", v10_4_4=release, master=master,
             consequence=effect, later_native="UNVERIFIED")
        for what, release, master, effect in changes
    ])
    copy(scratch/"issue_search.json", out/"upstream_search_results.json")
    history = read(scratch/"mitc_history.json")
    write(out/"mitc_file_history.json", [
        dict(commit=item["sha"], date=item["commit"]["committer"]["date"],
             summary=item["commit"]["message"].splitlines()[0], url=item["html_url"])
        for item in history
    ])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("native", type=Path)
    parser.add_argument("sources", type=Path)
    args = parser.parse_args()
    out, work = args.out, args.native
    sources(out, args.sources)
    checks = baseline(out, work)
    for name in ("reproduction_inputs.json", "solver_inputs.csv", "acceptance_metrics.json"):
        dest_name = "archived_acceptance_metrics.json" if name == "acceptance_metrics.json" else name
        copy(ARCHIVE/name, out/dest_name)
    env = read(work/"environment_before/metadata.json")
    upstream = read(work/"environment_before/upstream_source_verification.json")
    env["upstream_native_checkout"] = upstream
    env["native_source_status_after"] = read(work/"environment_after/upstream_source_verification.json")
    env["all_mapped_kratos_and_observer_libraries"] = read(work/"mapped_before.json")
    env["mapped_library_fingerprints_match_after"] = (
        env["all_mapped_kratos_and_observer_libraries"] == read(work/"mapped_after.json"))
    env["observer_fingerprints"] = [
        dict(sha256=line.split(maxsplit=1)[0], path=line.split(maxsplit=1)[1])
        for line in (out/"logs/observer_fingerprints.log").read_text().splitlines()
        if len(line.split()) >= 2 and len(line.split()[0]) == 64
    ]
    env["git_initial"] = ["## main...origin/main"]
    env["git_head"] = git("rev-parse", "HEAD")[0]
    env["relevant_source_fingerprints"] = {name: digests(Path(name)) for name in env["protected_sources"]}
    env["git_status_before_sealing"] = git("status", "--short", "--branch")
    env["ignored_local_roadmap"] = git("check-ignore", "WORK_PLAN.md")
    env["staged_files"] = git("diff", "--cached", "--name-only")
    write(out/"metadata.json", env)
    write(out/"acceptance_metrics.json", {
        "reproduction": {"comparison_relative": 2e-8, "comparison_absolute": 5e-12,
                         "expected_failures_count_as_reproduced": True},
        "smooth_condensed_derivative_relative": 1e-6,
        "archived_reference_enhanced_equilibrium_relative": 5e-13,
        "proposed_enhanced_equilibrium": {"absolute_N_per_mm": 1e-9, "relative": 5e-13},
        "proposed_rank_policy": {"relative_svd_rank": 1e-10, "roundoff_budget": 1e-7,
                                 "normwise_backward_error": 1e-12},
    })
    contact = read(out/"native/C02_C/material_projected_guarded.json")
    original_contact = Path(".build/taskc02/C_material_projected_guarded.json")
    guard = {
        "termination": contact["termination"], "accepted_count": len(contact["accepted"]),
        "rejected_finalized": contact["attempts"][-1]["finalized"],
        "rejected_output": contact["attempts"][-1]["output_written"],
        "status_control_pass": all(row["status"] == "PASS" for row in
                                   read(out/"native/C02_C/status_control.json")),
    }
    if original_contact.is_file():
        archived_contact = read(original_contact)
        guard["accepted_history_equals_local_archive"] = contact["accepted"] == archived_contact["accepted"]
    regression = {
        "material_07a": read(work/"material/summary.json")["status"],
        "section_tangent": read(work/"section/campaign_tangent.json")["status"],
        "section_atomic_injection_rows": len(rows(work/"section/atomic_failure_injection_checks.csv")),
        "section_atomic": all(r["status"] == "PASS" for r in
                              rows(work/"section/atomic_failure_injection_checks.csv")),
        "P05": rows(work/"P05/condensed_tangent_comparison.csv")[0],
        "S05": read(work/"S05_fail_fast/solver_campaign_summary.json"),
        "original_C02_C_material_guard": guard,
    }
    drill = rows(out/"drilling_candidate_comparison.csv")
    c1 = [r for r in drill if r["candidate"] == "reference_elastic_C1"]
    write(out/"summary.json", {
        "baseline_comparisons": len(checks),
        "baseline_disagreements": [c for c in checks if c["status"] != "REPRODUCED"],
        "eas_replica_rows": len(rows(out/"eas_update_replica_checks.csv")),
        "peer_cache_schedule_rows": len(rows(out/"opensees_cache_schedule_checks.csv")),
        "drilling_fixture_candidate_pairs": len(drill),
        "C1_worst_smooth_column_relative_error": max(float(r["max_column_fd_error"]) for r in c1),
        "C1_smooth_columns_per_fixture_minimum": min(int(r["smooth_columns"]) for r in c1),
        "regressions": regression,
        "native_execution_status": {r["execution"]: int(r["exit_status"]) for r in rows(out/"native_executions.csv")},
        "external_native": {"status": "NOT_EXECUTED", "reason":
                            "OpenSees and OpenSeesPy absent in Debian. Optional installation omitted."},
    })
    print(f"Compared {len(checks)} archived native and reference values")
    print(f"Collected {len(drill)} drilling candidate rows and bounded native regressions")


if __name__ == "__main__":
    main()
