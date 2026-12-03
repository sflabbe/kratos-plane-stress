"""Summarize closed campaign logs and generate portable vector figures."""

import argparse
from collections import Counter
import csv
import json
import math
from pathlib import Path

from scripts.task06b.plot import chart, select, source, xy
from scripts.task07bb.portable import write

RELATIVE = 1e-6


def length(vector):
    return math.sqrt(sum(x*x for x in vector))


def evidence_max(rows, column):
    return max(float(row[column]) for row in rows if row.get(column))


def figures(root):
    out = root / "figures"
    out.mkdir(exist_ok=True)
    equilibrated = select(source(root, "enhanced_equilibrium_reference"), route="native_sections")
    history = [(label, json.loads(select(equilibrated, case=f"square/{label}")[0]["residual_history"]))
               for label in ("E02", "P03", "P05", "P06")]
    chart(out, "enhanced_equilibrium_convergence", "Enhanced equilibrium at a fixed nodal target",
          "Enhanced Newton iteration", "Enhanced residual norm [N/mm]",
          [(label, list(enumerate(values))) for label, values in history], log_y=True)
    native = select(source(root, "enhanced_iteration_history"), case="square/P05", stage="trial")
    alpha = [json.loads(native[0]["alpha_before"])] + [json.loads(r["alpha_after"]) for r in native]
    chart(out, "enhanced_state_evolution", "P05 enhanced state during fixed-target synchronization",
          "Native verification callback count", "Enhanced variables [mm²]",
          [(f"Mode {i+1}", [(j, row[i]) for j, row in enumerate(alpha)]) for i in range(5)])

    fd = source(root, "condensed_fd_columns")
    steps = sorted({float(r["step"]) for r in fd})
    cases = ("square/E03", "square/P03", "square/P06", "slender/P05")
    chart(out, "condensed_fd_error", "Worst smooth derivative error at each perturbation",
          "log₁₀ dimensionless step", "Scaled relative error",
          [(case, [(math.log10(step), evidence_max(
              [r for r in select(fd, case=case) if float(r["step"]) == step], "scaled_error"))
                   for step in steps if any(float(r["step"]) == step for r in select(fd, case=case))])
           for case in cases], log_y=True)
    base = [r for r in select(fd, case="square/P05", step="6e-08") if r["column"].isdigit()]
    values = [(float(r["column"]), length(json.loads(r["independent"]))) for r in base]
    chart(out, "native_and_reference_condensed_tangent", "P05 reduced tangent without drilling",
          "Nodal degree-of-freedom index", "Scaled column norm [N/mm]",
          [("Independent Schur tangent", values),
           ("Native tangent", [(float(r["column"]), length(json.loads(r["native"]))) for r in base]),
           ("Equilibrated residual derivative", [(float(r["column"]), length(json.loads(r["measured"])))
                                                 for r in base])])

    def amplitude_rows():
        return sorted([row for row in select(source(root, "drilling_missing_term_comparison"), step="6e-08")
                       if row["case"] == "D04" or row["case"].startswith("D04_a")],
                      key=lambda row: float(row["amplitude_rad"]))

    amplitude = amplitude_rows()
    chart(out, "drilling_error_by_amplitude", "D04 missing drilling derivative by prescribed rotation",
          "Normal-rotation amplitude [rad]", "Scaled tangent norm [N/mm]",
          [("Measured discrepancy", xy(amplitude, "amplitude_rad", "scaled_missing_norm")),
           ("Coefficient derivative term", xy(amplitude, "amplitude_rad", "scaled_predicted_omission"))])
    frozen = [r for r in select(source(root, "drilling_full_derivative_checks"), step="6e-08")
              if r["case"] in {"D01", "D02", "D03", "D04", "D05"}]
    chart(out, "drilling_frozen_and_recomputed", "Frozen and recomputed drilling derivative",
          "Drilling fixture number", "Scaled tangent norm [N/mm]",
          [(name, [(int(r["case"][1:]), float(r[key])) for r in frozen]) for
           name, key in (("Frozen coefficient", "frozen_norm"), ("Recomputed coefficient", "recomputed_norm"))])
    path = source(root, "enhanced_loading_path")
    chart(out, "enhanced_singular_values", "Smallest enhanced-block singular value through a plastic path",
          "Accepted load-step index", "Smallest singular value [N/mm³]",
          [(geom, [(i+1, float(r["sigma_min"])) for i, r in enumerate(select(path, geometry=geom))])
           for geom in ("square", "distorted", "slender")], log_y=True)
    shape = [r for r in source(root, "distorted_element_checks") if r["case"].endswith("/P05")]
    shape.sort(key=lambda r: float(r["jacobian_ratio"]))
    drill_error = {r["case"]: r["complete_relative_error"] for r in
                   select(source(root, "drilling_full_derivative_checks"), step="6e-08")}
    chart(out, "geometry_derivative_error", "Derivative discrepancy across planar geometries",
          "Maximum/minimum Gauss Jacobian", "Scaled relative discrepancy",
          [("Isolated EAS, P05", xy(shape, "jacobian_ratio", "native_schur_error")),
           ("Default drilling, D04", [(float(r["jacobian_ratio"]),
                                       float(drill_error[f"D04_{r['geometry']}"])) for r in shape])], log_y=True)
    newton = source(root, "global_newton_history")
    chart(out, "native_newton_history", "Free-DOF Newton convergence and rejected iterations",
          "Native iteration", "Free residual norm [solver units]",
          [(label, xy(select(newton, case=case, step=step), "iteration", "residual_solver_l2"))
           for label, case, step in (("S01 elastic", "S01_elastic", "1"),
                                     ("S02 membrane–shear", "S02_membrane_shear", "1"),
                                     ("S03 distortion (rejected)", "S03_coupled_bending_shear", "1"),
                                     ("S04 default drilling, step 2", "S04_default_drilling", "2"))], log_y=True)


def execution_rows(root, name, headers=True):
    with (root / name).open(newline="", encoding="utf-8") as file:
        rows = list(csv.DictReader(file, fieldnames=None if headers else ("execution", "exit_status", "log")))
    for row in rows:
        row["exit_status"] = int(row["exit_status"])
        if not (root / row["log"]).is_file():
            raise RuntimeError(f"Execution log missing: {row}")
    return rows


def summarize(root):
    baseline = json.loads((root / "baseline_evidence_closure.json").read_text())
    upstream = json.loads((root / "upstream_source_verification.json").read_text())
    candidates = source(root, "condensed_tangent_comparison")
    drilling = source(root, "drilling_full_derivative_checks")
    native_drill_fd = source(root, "drilling_native_fd")
    solver = source(root, "free_dof_solver_controls")
    drill_summary = json.loads((root / "drilling_campaign_summary.json").read_text())
    regressions = execution_rows(root, "regression_executions.csv")
    retries = execution_rows(root, "regression_material_retry.csv", headers=False)
    native = execution_rows(root, "native_executions.csv")
    actual = source(root, "strategy_accepted_layer_history_checks")
    synced = source(root, "accepted_layer_history_checks")
    blocks = source(root, "uncondensed_tangent_blocks")
    reference = source(root, "independent_section_integration")
    branches = source(root, "tangent_branch_coverage")
    uncondensed_fd = source(root, "fixed_alpha_derivative_checks")
    uncondensed_best = {}
    for row in uncondensed_fd:
        key = (row["case"], row["block"], row["column"])
        if row.get("scaled_error"):
            error = float(row["scaled_error"])
            uncondensed_best[key] = min(error, uncondensed_best.get(key, math.inf))
    branch_states = Counter(r["status"] for r in branches)
    histories_pass = all(r["status"] == "PASS" for r in [*synced, *actual])
    geometry_pass = all(r["status"] == "PASS" for r in source(root, "element_operator_checks"))
    equilibrium_exceptions = [f"{r['case']}/{r['step']}" for r in solver
                              if r["solver_accepted"] == "True" and r["enhanced_equilibrium_pass"] != "True"]
    rejected = [f"{r['case']}/{r['step']}" for r in solver if r["solver_accepted"] == "False"]
    gate0 = baseline["status"] == "PASS" and upstream["identical"]
    gate1_now = all(r["status"] == "PASS" for r in source(root, "enhanced_equilibrium_native"))
    gate2_ref = all(r["reference_status"] == "PASS" for r in candidates)
    gate2_native = all(r["native_status"] == "PASS" for r in candidates)
    worst_drill = evidence_max(drilling, "complete_relative_error")
    gate3_experiment = drill_summary["status"] == "PASS" and all(
        float(r["native_vs_reference_error"]) <= RELATIVE for r in native_drill_fd)
    gates = {
        "0_baseline_evidence": {"status": "PASS" if gate0 else "FAIL"},
        "1_enhanced_equilibrium": {
            "status": ("PASS WITH DOCUMENTED LIMITATIONS" if equilibrium_exceptions else "PASS")
            if gate1_now and geometry_pass and histories_pass else "FAIL",
            "native_automatic_enhanced_acceptance": "FAIL" if equilibrium_exceptions else "PASS",
            "accepted_without_enhanced_equilibrium": equilibrium_exceptions,
        },
        "2_isolated_condensed_tangent": {
            "status": "PASS" if gate2_ref and gate2_native else "FAIL",
            "mathematical_reference": "PASS" if gate2_ref else "FAIL",
            "unchanged_native_at_synchronized_state": "PASS" if gate2_native else "FAIL",
        },
        "3_drilling_distortion_and_conditioning": {
            "status": "PASS WITH DOCUMENTED LIMITATIONS" if gate3_experiment else "FAIL",
            "unchanged_default_drilling_derivative": "FAIL" if worst_drill > RELATIVE else "PASS",
            "rejected_solver_steps": rejected,
        },
    }
    write(root / "gate_summary.json", gates)
    summary = {
        "task": "07b-C1", "investigation_status": "COMPLETE",
        "unchanged_native_general_derivative_and_acceptance": "FAIL",
        "readiness_07b_C2": "BLOCKED pending owner review of native EAS acceptance, default drilling and conditioning",
        "gates": gates, "native_executions": native, "regression_executions": [*regressions, *retries],
        "native_regression_summary": json.loads(
            (root / "regression/established/regression_metadata.json").read_text())["groups"],
        "element_configurations": len(candidates), "branch_pairs": branch_states,
        "accepted_synchronized_history_checks": len(synced), "accepted_strategy_history_checks": len(actual),
        "worst_scaled_errors": {
            "section_tangent_reference": evidence_max(reference, "max_section_tangent_error"),
            "uncondensed_native_blocks": max(evidence_max(blocks, k) for k in
                                             ("kuu_error", "kua_error", "kau_error", "haa_error")),
            "uncondensed_fixed_history_fd_best_per_column": max(uncondensed_best.values()),
            "uncondensed_fixed_history_fd_all_step_max": evidence_max(uncondensed_fd, "scaled_error"),
            "mathematical_reduced_fd": evidence_max(candidates, "max_reference_best_error"),
            "native_schur": evidence_max(candidates, "native_schur_error"),
            "native_reduced_fd": evidence_max(candidates, "max_native_best_error"),
            "default_drilling_complete_matrix": worst_drill,
            "unexplained_drilling_derivative": drill_summary["worst_remaining_scaled_relative"],
        },
        "uncondensed_fixed_history_fd_over_tolerance_steps": sum(
            float(r["scaled_error"]) > RELATIVE for r in uncondensed_fd if r.get("scaled_error")),
        "production_implementation_changed": False, "git_commits_created": False,
    }
    write(root / "summary.json", summary)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    figures(args.out)
    summarize(args.out)
    print("Nine figures and gate summaries generated from archived results")


if __name__ == "__main__":
    main()
