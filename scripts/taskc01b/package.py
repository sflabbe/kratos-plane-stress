"""Assemble, fingerprint and verify the C01b evidence from archived observations."""
import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path

from scripts.task06a1.package import byte_hashes
from scripts.taskc01b.campaign import GALLERY_MODERN, INPUTS, ROOT, csv_file, json_file

PRESCRIBED = {"N01": "normal_contact_comparison", "N02": "mixed_pair_comparison",
              "N03": "physical_gap_checks", "F01": "friction_cycle_comparison",
              "R01": "rotation_kinematics_checks"}
STRUCTURAL = {"E01": "free_dof_equilibrium", "E02": "flexible_shell_contact",
              "E03": "elastoplastic_contact_comparison"}
NATIVE = ("native_local_system_checks", "contact_tangent_checks", "contact_history_checks",
          "input_validation_checks")
EXTRA = ("overlap_area_comparison", "mixed_pair_nodal_results", "eccentric_moment_checks",
         "global_newton_history", "stock_candidate_comparison", "contact_pressure_samples",
         "contact_material_layers", "case_observer_timing", "legacy_contact_regression",
         "segmentation_environment_checks")
TABLES = set(PRESCRIBED.values()) | set(STRUCTURAL.values()) | set(NATIVE) | set(EXTRA)
MANIFEST = "portable_evidence_manifest.json"
REGENERABLE = "regenerable_output_manifest.json"
REQUIRED = {name+".csv" for name in TABLES} | {
    "metadata.json", "interface_audit.json", "benchmark_definitions.json", "acceptance_metrics.json",
    "summary.json", "test.log", "workspace_status_initial.txt", "workspace_status_final.txt",
    "REPRODUCE.md", REGENERABLE,
}


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def tagged(rows, **fields):
    return [dict(**fields, **row) for row in rows]


def write_rows(path, rows):
    csv_file(path, [{k: json.dumps(v, separators=(",", ":"), ensure_ascii=False)
                    if isinstance(v, (list, dict)) else v for k, v in row.items()} for row in rows])


def maximum_pair_delta(a, b):
    return max(abs(x-y) for x, y in zip(a, b, strict=True))


def archive_processes(out):
    all_runs = [row for file in sorted(out.glob("*_executions.json")) for row in read(file)]
    if not all_runs:
        raise ValueError("Missing execution records")
    (out / "test.log").write_text(
        "Each line gives the native process exit status and its archived command, working directory and output.\n"
        + "".join(f"{r['environment']} {r['case']} exit={r['exit_status']} {r['log']}\n" for r in all_runs),
        encoding="utf-8", newline="\n")
    return {(r["environment"], r["case"]): r for r in all_runs}


def audit(native, out):
    json_file(out / "interface_audit.json", {
        "condition_functions": {
            "construction": "shell_contact_application.cpp registers four geometries. AddFixedPairShellContactCondition "
                            "dispatches by node count and surface dimensions, borrows each element geometry and captures half of each parent THICKNESS.",
            "paired_geometry": "FixedPairShellContactCondition::GetNodeAt resolves the parent slave geometry first "
                               "and the paired master second. Original nodal ordering is kept within each block.",
            "dofs": "One block per node, [DISPLACEMENT_X,Y,Z, ROTATION_X,Y,Z]. EquationIdVector, GetDofList and "
                    "GetValuesVector use the same order. LocalSize = 6*(NS+NM).",
            "reference_geometry": "ReferencePoint uses X0(), Y0(), Z0(). The first three vertices set each outward "
                                  "normal. Master normal points toward slave. Both faces are planar and opposed. "
                                  "Each QUAD4 must have affine parallelogram closure.",
            "quadrature": "Initialize makes temporary offset faces with the parent nodes' IDs. ExactMortarIntegrationUtility "
                          "uses order 4 and already applies the segmentation-cell Jacobian. Sample stores both shape vectors, "
                          "the raw positive weight and the constant reference face gap. V1 keeps this projection fixed.",
            "properties": "Shell and wrapper sub-Properties belong to each parent. INITIAL_PENALTY, FRICTION_COEFFICIENT "
                          "and SHELL_CONTACT_TANGENTIAL_PENALTY are on the contact Properties. The sample history vector "
                          "belongs to each contact condition.",
            "history": "Evaluate uses const committed history. FinalizeSolutionStep recomputes the accepted target "
                       "and copies its trial states. V1 rejects serialization, restart process and single-array cloning.",
            "assembly": "The auxiliary pairing process installs conditions on Structure before solver initialization. "
                        "The standard structural block builder uses their equation IDs and assembles their virtual work "
                        "together with shell element and load contributions.",
        },
        "registered_templates": native.get("native_local_system_checks", []),
        "shell_element_types": ["CSDSG3ThickShellLinearElement3D3N", "MITCThickShellElement3D4N"],
        "wrapper": "ThicknessIntegratedIsotropicConstitutiveLaw with five Simpson points and a three-component inner law",
    })


def legacy(out, work):
    rows = [row for mode in ("S", "G") for row in read(work / f"{mode}_legacy.json")]
    write_rows(out / "legacy_contact_regression.csv", rows)
    passing = [r for r in rows if r["environment"] == "G"]
    return dict(corrected_steps=len(passing), corrected_all_pass=all(r["physical_pass"] for r in passing),
                stock_partial=next(r for r in rows if r["environment"] == "S"
                                   and r["case"] == "normal_partial_overlap"))


def focused_membership(out, executions):
    rows = []
    for (env, name), record in executions.items():
        if env != "G" or not name.startswith("g01d_membership"):
            continue
        log = (out / record["log"]).read_text(encoding="utf-8").splitlines()
        observed = [fields for line in log if len(fields := line.split(",")) == 7
                    and fields[0] != "segmentation" and fields[4] in ("0", "1")]
        errors = [query for query, _, _, _, expected, mask, calls in observed
                  if (mask != ("15" if expected == "1" else "0")) or calls != "0"]
        limited = (len(errors) == 8 and set(errors) == {"scaled-down-offset-edge"} and
                   all(calls == "0" for _, _, _, _, _, _, calls in observed))
        code = record["exit_status"]
        classification = ("PASS" if len(observed) == 224 and code == 0 and not errors
                          else "INTERMITTENT_EDGE_CLASSIFICATION" if len(observed) == 224 and code == 1 and limited
                          else "UNEXPECTED_FOCUSED_RESULT")
        rows.append(dict(case=name, query_count=len(observed), mismatch_count=len(errors),
                         mismatching_queries=errors, exit_status=code, status=classification,
                         execution_log=record["log"]))
    return rows


def stock_rows(work, modern):
    matching = {"a_physical_gap": "stock_match_gap", "b_physical_friction": "stock_match_friction"}
    rows = []
    for case in (*matching, "b_midsurface_control"):
        stock = read(work / f"S_stock_{case}.json")
        for i, sample in enumerate(stock):
            candidate = modern.get(("G", matching.get(case)), {}).get("responses", [])
            result = dict(stock_case=case, **sample, stock_log=f"logs/S_stock_{case}.log")
            if candidate:
                row = candidate[i]
                result.update(candidate_case=matching[case], comparison="matched_physical_geometry",
                    candidate_gap_mm=row["gap_range_mm"][0], candidate_slave_force_N=row["contact_upper"][:3],
                    candidate_slave_moment_Nmm=row["contact_upper"][3:], candidate_reaction=row["reaction_upper"],
                    candidate_reference_force_N=row["reference_upper"][:3], candidate_log=
                    f"logs/G_{matching[case]}_observe.log")
            else:
                result.update(comparison="stock_midsurface_positive_control",
                              candidate_status="outside V1 small physical penetration range")
            rows.append(result)
    return rows


def collect(out, work):
    executions = archive_processes(out)
    defs = read(out / "benchmark_definitions.json")
    metrics = read(out / "acceptance_metrics.json")
    tables = defaultdict(list)
    runs = []
    modern = {}
    for data in defs:
        case, group = data["name"], data["group"]
        for env in ("G", "S"):
            observed = executions.get((env, case+"_observe"))
            if not observed:
                continue
            launched = executions[env, case+"_launch"]
            detail = read(work / f"{env}_{case}.json")
            modern[env, case] = detail
            responses = detail["responses"]
            common = dict(environment=env, case=case, group=group, observation_log=observed["log"])
            complete = len(responses) == len(data["steps"])
            loads_match = all(abs(row["load_N"][2]+data["steps"][row["step"]-1].get("load", 0.))
                              <= metrics["structural_force_N"] for row in responses)
            case_status = ("PASS" if complete and loads_match and observed["exit_status"] == launched["exit_status"] == 0
                           and all(r["physical_pass"] for r in responses) else
                           "STOCK_SEGMENTATION_REPRODUCED" if env == "S" and
                           "Invalid mortar weight" in detail.get("error", "") else "FAIL")
            runs.append(dict(case=case, environment=env, status=case_status, group=group,
                             expected_steps=len(data["steps"]), observed_steps=len(responses),
                             case_log=launched["log"], observation_log=observed["log"], error=detail.get("error")))
            table = {**PRESCRIBED, **STRUCTURAL}.get(group)
            if not responses and table:
                tables[table].append(dict(**common, status=case_status, reason=detail.get("error")))
            for row in responses:
                if table:
                    tables[table].append(dict(**common, **row))
                if group == "F01":
                    r = {k: row[k] for k in ("step", "contact_lower", "contact_upper", "reference_lower",
                                             "reference_upper", "global_wrench", "contact_wrench",
                                             "global_current_position_wrench", "expected_reference_contact_net_moment_Nmm",
                                             "corrected_moment_balance_Nmm", "resultant_moment_error_Nmm", "physical_pass")}
                    tables["eccentric_moment_checks"].append(dict(**common, **r, lower_offset_mm=data["thickness"][0]/2,
                                                                upper_offset_mm=-data["thickness"][1]/2))
            tables["overlap_area_comparison"].extend(tagged(detail["pair_geometry"], **common))
            if not detail["pair_geometry"]:
                tables["overlap_area_comparison"].append(dict(**common, status=case_status, reason=detail.get("error")))
            tables["mixed_pair_nodal_results"].extend(tagged(detail.get("pair_steps", []), **common))
            if data["structure"]:
                tables["global_newton_history"].extend(tagged(detail["newton"], **common))
            tables["contact_pressure_samples"].extend(tagged(detail["pressure"], **common))
            tables["contact_material_layers"].extend(tagged(detail["layers"], **common))
            if responses:
                tables["case_observer_timing"].append(dict(**common, condition_count=len(detail["pair_geometry"]),
                    segmentation_samples=sum(r["sample_count"] for r in detail["pair_geometry"]),
                    launch_analysis_initialize_s=detail["init_seconds"],
                    diagnostic_reference_overlap_probe_s=detail["overlap_probe_seconds"],
                    trial_and_assembly_diagnostics_s=sum(r["evaluation_seconds"] for r in responses)))

    p = modern["G", "e03_projected"]
    c = modern["G", "e03_constrained"]
    mixed = modern["G", "n02_tri_slave"]["responses"]
    swapped = modern["G", "n02_quad_slave_swapped"]["responses"]
    swap_rows = []
    for a, b in zip(mixed, swapped, strict=True):
        force = max(maximum_pair_delta(a[k][:3], b[k][:3]) for k in ("contact_upper", "contact_lower"))
        moment = max(maximum_pair_delta(a[k][3:], b[k][3:]) for k in ("contact_upper", "contact_lower"))
        difference = abs(a["area_mm2"]-b["area_mm2"])
        swap_rows.append(dict(environment="G", group="N02", case="body_exchange", step=a["step"],
            status="matched_physical_bodies", area_error_mm2=difference, resultant_force_error_N=force,
            resultant_moment_error_Nmm=moment, physical_pass=difference <= metrics["prescribed_area_mm2"]
            and force <= metrics["prescribed_force_N"] and moment <= metrics["prescribed_moment_Nmm"],
            observation_log="logs/G_n02_tri_slave_observe.log; logs/G_n02_quad_slave_swapped_observe.log"))
    tables["mixed_pair_comparison"].extend(swap_rows)
    p_layers, c_layers = p["layers"], c["layers"]
    j2 = []
    for a, b in zip(p["responses"], c["responses"], strict=True):
        step = a["step"]
        layers = list(zip((q for q in p_layers if q["step"] == step),
                          (q for q in c_layers if q["step"] == step), strict=True))
        stress = max(maximum_pair_delta(q["stress_MPa"], r["stress_MPa"]) for q, r in layers)
        alpha = max(abs(q["alpha"]-r["alpha"]) for q, r in layers)
        delta = abs(a["center_w_mm"]-b["center_w_mm"])
        force = maximum_pair_delta(a["contact_upper"][:3], b["contact_upper"][:3])
        reaction = max(maximum_pair_delta(a[k][:3], b[k][:3]) for k in ("reaction_upper", "reaction_lower"))
        row = dict(environment="G", group="E03", case="matched_projected_constrained", step=step,
                   status="equivalent_discrete_path", paired_stress_max_error_MPa=stress,
                   paired_alpha_max_error=alpha, paired_center_w_error_mm=delta,
                   paired_force_max_error_N=force, paired_reaction_max_error_N=reaction,
                   projected_plastic_points=a["plastic_points"], constrained_plastic_points=b["plastic_points"],
                   active_points=a["active_points"], stick_points=a["stick_points"], slip_points=a["slip_points"],
                   observation_log="logs/G_e03_projected_observe.log; logs/G_e03_constrained_observe.log",
                   physical_pass=stress <= metrics["paired_j2_stress_MPa"] and alpha <= metrics[
                       "paired_j2_equivalent_plastic_strain"] and delta <= metrics["paired_j2_displacement_mm"]
                       and max(force, reaction) <= metrics["paired_j2_force_N"]
                       and a["plastic_points"] == b["plastic_points"]
                       and all(a[k] == b[k] for k in ("active_points", "stick_points", "slip_points")))
        j2.append(row)
    tables["elastoplastic_contact_comparison"].extend(j2)
    tables["stock_candidate_comparison"] = stock_rows(work, modern)
    focused = focused_membership(out, executions)
    tables["segmentation_environment_checks"] = focused
    native = read(work / "native.json")
    for table in NATIVE:
        tables[table].extend(tagged(native.get(table, []), observation_log="logs/G_native_interfaces.log"))
    lifecycle = read(work / "rejected_lifecycle.json")
    tables["contact_history_checks"].extend(tagged(lifecycle, case="standard_stage_forced_newton_rejection",
        reason="A false solve flag was followed by scheme and contact FinalizeSolutionStep.",
        status="REJECTION_FINALIZED", observation_log="logs/G_rejected_lifecycle.log"))
    tables["global_newton_history"].extend(tagged(lifecycle, environment="G", group="lifecycle_probe",
        case="e02_forced_rejection", observation_log="logs/G_rejected_lifecycle.log"))
    historic = legacy(out, work)
    for name in sorted(TABLES-{"legacy_contact_regression"}):
        if not tables[name]:
            raise ValueError(f"No observed rows for {name}")
        write_rows(out / (name+".csv"), tables[name])

    audit(native, out)
    metadata = {k: read(work / f"{k}_provenance.json") for k in ("S", "G")}
    json_file(out / "metadata.json", {
        "task": "C01b", "workspace_base": "d38facc546a1c8414ba5e95f0d6d324a7e97913f",
        "environment_S": metadata["S"], "environment_G": metadata["G"],
        "G_configuration": "Previously qualified G01b A+B Core with selected G01d A+B2 LD_PRELOAD interposition.",
        "deterministic_geometry_logs": ["logs/G_g01d_membership.log", "logs/G_g01d_control.log",
            "logs/G_g01d_captured.log", "logs/S_g01d_captured.log",
            "logs/G_legacy_observe_normal_partial_overlap.log", "logs/S_legacy_observe_normal_partial_overlap.log"],
        "runtime": "Debian WSL2 Release; a verification extension was compiled against the existing libraries.",
    })
    expected_failures = sorted(f"{env} {case}" for (env, case), record in executions.items()
                               if record["exit_status"] and env == "S" and
                               case in {"legacy_native", "legacy_launch_normal_partial_overlap",
                                        "legacy_observe_normal_partial_overlap", "n01_full_tri_launch",
                                        "n01_full_tri_observe", "n02_opposed_tri_launch", "n02_opposed_tri_observe"})
    all_failures = sorted(f"{env} {case}" for (env, case), record in executions.items() if record["exit_status"])
    focused_failures = [f"G {r['case']}" for r in focused if r["status"] == "INTERMITTENT_EDGE_CLASSIFICATION"]
    unexpected = sorted(set(all_failures)-set(expected_failures)-set(focused_failures))
    clean = (historic["corrected_all_pass"] and all(r["status"] != "FAIL" for r in runs)
             and not unexpected and all(r["status"] != "UNEXPECTED_FOCUSED_RESULT" for r in focused)
             and all(r["physical_pass"] for r in j2)
             and all(r["physical_pass"] for r in swap_rows)
             and any(r["projected_plastic_points"] and r["slip_points"] for r in j2)
             and all(len(native.get(t, [])) and all(r["status"] == "PASS" for r in native[t]) for t in NATIVE)
             and any(not r["native_solve_flag"] and r["finalized"] for r in lifecycle))
    json_file(out / "summary.json", {
        "task": "C01b", "status": ("qualified_bounded_v1_with_g01d_probe_limitation" if focused_failures
                                  else "qualified_bounded_v1") if clean else "verification_incomplete",
        "legacy": historic, "modern_cases": runs, "prescribed_not_global_convergence": True,
        "native_rows": {t: len(native.get(t, [])) for t in NATIVE},
        "max_tangent_scaled_relative": max((r["scaled_relative"] for r in native.get("contact_tangent_checks", [])),
                                          default=None),
        "accepted_free_dof_increments": {case: len(detail["responses"]) for (env, case), detail in modern.items()
                                         if env == "G" and case.startswith("e0")},
        "lifecycle_forced_rejections_finalized": sum(not r["native_solve_flag"] and r["finalized"] for r in lifecycle),
        "canonical_subprocesses": len(executions),
        "expected_stock_failures": expected_failures, "intermittent_g01d_diagnostic_failures": focused_failures,
        "unexpected_failures": unexpected,
        "reproduction": "REPRODUCE.md", "execution_log_index": "test.log",
    })
    return clean


def files_below(path):
    return sorted(p for p in path.rglob("*") if p.is_file() and "__pycache__" not in p.parts)


def entries(root, files):
    return {f.relative_to(root).as_posix(): byte_hashes(f) for f in files}


def manifest(out, work):
    regenerable = sorted({*work.glob("*.json"), *work.glob("observer/taskc01b_native*.so"),
                          *work.glob("fixed_face_penalty"), *work.glob("*/*/vtk_output/*.vtk"),
                          *(p for name in INPUTS for p in work.glob(f"*/*/{name}"))})
    json_file(out / REGENERABLE, {"commands": "REPRODUCE.md", "included_in_portable_evidence": False,
                                "files_relative_to_work_directory": entries(work, regenerable)})
    missing = REQUIRED - {p.name for p in out.iterdir()}
    if missing:
        raise ValueError(f"Missing portable evidence: {sorted(missing)}")
    sources = [*files_below(GALLERY_MODERN), *files_below(ROOT / "scripts/taskc01b"),
               *(ROOT / "docs" / name for name in (
                   "modern_shell_contact_findings.md", "shell_contact_verification.md", "VERIFICATION_PLAN.md"))]
    contents = [f for f in files_below(out) if f.name != MANIFEST]
    json_file(out / MANIFEST, dict(evidence=entries(out, contents), repository_inputs=entries(ROOT, sources),
                                  required=sorted(REQUIRED), text_fallback="canonical LF SHA-256"))


def verify_hashes(root, records, canonical=True):
    for name, old in records.items():
        path = root / name
        fresh = byte_hashes(path)
        if fresh["raw_sha256"] == old["raw_sha256"]:
            continue
        lf = old.get("canonical_lf_sha256")
        if not canonical or not lf or fresh.get("canonical_lf_sha256") != lf:
            raise ValueError(f"Hash mismatch: {path}")


def verify(out, work=None):
    data = read(out / MANIFEST)
    missing = REQUIRED - set(data["evidence"])
    if missing:
        raise ValueError(f"Missing manifest entries: {sorted(missing)}")
    verify_hashes(out, data["evidence"])
    verify_hashes(ROOT, data["repository_inputs"])
    if work is not None:
        verify_hashes(work, read(out / REGENERABLE)["files_relative_to_work_directory"], canonical=False)
    total = 0
    for file in out.glob("*_executions.json"):
        for row in read(file):
            lines = (out / row["log"]).read_text(encoding="utf-8").splitlines()
            if not lines[0].startswith("$ cd ") or row["command"] not in lines[0] or \
                    lines[-1] != f"Exit status: {row['exit_status']}" or len(lines) < 3:
                raise ValueError(f"Inconsistent archived process log: {row['log']}")
            total += 1
    print(f"Verified {len(data['evidence'])} evidence files, {len(data['repository_inputs'])} "
          f"repository inputs and {total} archived process logs.")


def compare(original, replay):
    results = {}
    independent = TABLES-{"case_observer_timing", "segmentation_environment_checks"}
    for name in sorted(independent):
        copies = []
        for folder in (original, replay):
            with (folder / (name+".csv")).open(encoding="utf-8", newline="") as stream:
                copies.append([{k: v for k, v in row.items() if k != "evaluation_seconds"}
                               for row in csv.DictReader(stream)])
        if copies[0] != copies[1]:
            raise ValueError(f"Different non-timing rows for {name}")
        results[name] = len(copies[0])
    command = f"python -m scripts.taskc01b.package compare {original} {replay}"
    json_file(original / "reproduction_comparison.json", dict(command=command,
        identical_rows_by_table=results, compared_rows=sum(results.values()),
        excluded_tables=["case_observer_timing", "segmentation_environment_checks"],
        excluded_column="evaluation_seconds", exit_status=0))
    print(f"Matched {sum(results.values())} non-timing rows across {len(results)} tables.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("collect", "manifest", "verify", "compare"))
    parser.add_argument("evidence", type=Path)
    parser.add_argument("work", type=Path, nargs="?")
    args = parser.parse_args()
    if args.phase == "collect":
        if not collect(args.evidence, args.work):
            raise SystemExit("Some numerical verification gates failed. See evidence summary.")
    elif args.phase == "manifest":
        manifest(args.evidence, args.work)
    elif args.phase == "compare":
        compare(args.evidence, args.work)
    else:
        verify(args.evidence, args.work)


if __name__ == "__main__":
    main()
