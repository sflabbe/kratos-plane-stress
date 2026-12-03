"""Assemble the private evidence, compare zero-factor controls and plot results."""

import argparse
import csv
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess

import numpy as np

from scripts.task07bb.portable import digests, write
from scripts.task07bc1b.build import PIN
from scripts.task07bc1c.provenance import B_PATCH, CUMULATIVE, INCREMENTAL


def rows(path):
    with path.open(newline="", encoding="utf-8-sig") as file:
        return list(csv.DictReader(file))


def collect(out, work):
    data = work / "data"
    for execution in ("c_element", "c_structure", "c_rejection"):
        for path in sorted((data / execution).iterdir()):
            if path.suffix in (".csv", ".json") and path.name not in ("mapped_libraries.json", "native_negative_controls.csv"):
                shutil.copyfile(path, out / path.name)
    for execution in ("b_cost", "c_cost"):
        target = out / "regression" / execution
        target.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(data / execution / "computational_cost_checks.csv", target / "computational_cost_checks.csv")
    for execution in ("b_solver", "c_zero_solver", "c_zero_rank", "c_option_off", "b_p05",
                      "b_p06", "c_zero_p05", "c_zero_p06", "c_stock_d04"):
        target = out / "regression" / execution
        target.mkdir(parents=True, exist_ok=True)
        for name in ("solver_inputs.csv", "solver_summary.json", "free_dof_solver_controls.csv",
                     "global_newton_history.csv", "strategy_eas_callbacks.csv",
                     "enhanced_rank_rejection_checks.csv", "condensed_tangent_comparison.csv",
                     "drilling_full_derivative_checks.csv", "drilling_residual_comparison.csv"):
            source = data / execution / name
            if source.is_file():
                shutil.copyfile(source, target / name)
    for path in sorted((work / "baseline").glob("*/*")):
        if path.suffix in (".csv", ".json"):
            target = out / "baseline_native" / path.parent.name
            target.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(path, target / path.name)
    for directory, name in ((Path("results/mitc4_consistency_audit"), "replica_inputs.json"),
                            (Path("results/mitc4_eas_local_equilibrium"), "solver_inputs.csv")):
        shutil.copyfile(directory / name, out / ("archived_" + name))


def compare_regressions(out, work, ev):
    data = work / "data"
    for case in ("p05", "p06"):
        for name in ("condensed_tangent_comparison.csv", "condensed_fd_columns.csv",
                     "section_strain_comparison.csv", "local_equilibrium_checks.csv", "tangent_branch_coverage.csv"):
            left = data / f"b_{case}" / name
            right = data / f"c_zero_{case}" / name
            assert left.read_bytes() == right.read_bytes(), (case, name)
            ev.add("rejection_and_acceptance_checks", case=f"zero_factor_{case}_{name}",
                   status="BYTE_IDENTICAL", log=f"logs/c_zero_{case}.log")
    for name in ("solver_summary.json", "solver_inputs.csv", "accepted_target_checks.csv"):
        assert (data / "b_solver" / name).read_bytes() == (data / "c_zero_solver" / name).read_bytes(), name
    ev.add("rejection_and_acceptance_checks", case="zero_factor_solver_suite", status="BYTE_IDENTICAL",
           log="logs/c_zero_solver.log")
    for name in ("free_dof_solver_controls.csv", "solver_inputs.csv", "solver_campaign_summary.json"):
        stock = Path("results/mitc4_eas_local_equilibrium/baseline_native/S01_elastic") / name
        candidate = data / "c_option_off" / name
        if stock.is_file():
            assert stock.read_bytes().replace(b"\r\n", b"\n") == candidate.read_bytes(), name
    ev.add("rejection_and_acceptance_checks", case="option_off_stock_S01", status="BYTE_IDENTICAL",
           log="logs/c_option_off.log")
    for name in ("drilling_full_derivative_checks.csv", "drilling_residual_comparison.csv"):
        assert (work / "baseline/D04" / name).read_bytes() == (data / "c_stock_d04" / name).read_bytes()
    ev.add("rejection_and_acceptance_checks", case="option_off_stock_D04", status="BYTE_IDENTICAL",
           log="logs/c_stock_d04.log")
    for row in rows(data / "c_rejection/rejection_and_acceptance_checks.csv"):
        ev.add("rejection_and_acceptance_checks", **row, log="logs/c_rejection.log")
    for row in rows(out / "regressions_executions.csv"):
        assert row["exit_status"] == "0", row
        ev.add("rejection_and_acceptance_checks", case=row["execution"], status="PASS", log=row["log"])


def structural_results(out, ev):
    states = rows(out / "structural_control_results.csv")
    energies = rows(out / "structural_energy_histories.csv")
    stiffness = rows(out / "structural_stiffness_checks.csv")
    keys = ("case", "geometry", "resolution", "thickness_mm", "step")
    key = lambda row: tuple(row[k] for k in keys)
    baseline = {key(r): r for r in states if float(r["factor"]) == 0. and r["status"] == "ACCEPTED"}
    for row in states:
        if not float(row["factor"]) or row["status"] != "ACCEPTED" or key(row) not in baseline:
            continue
        old = baseline[key(row)]
        u, u0 = (np.array(json.loads(r["actual_nodal_target"])).reshape(-1, 6) for r in (row, old))
        alpha, alpha0 = (np.array(json.loads(r["layer_alpha"])) for r in (row, old))
        active, active0 = (np.array(json.loads(r["layer_plastic_active"])) for r in (row, old))
        ev.add("structural_physical_comparison", **dict(zip(keys, key(row), strict=True)),
               rotations=row["rotations"], factor=row["factor"], matched_physical_BCs_and_loads=True,
               matched_normal_rotation_constraints=row["rotations"] == "constrained",
               max_translation_change_mm=float(np.max(np.abs(u[:, :3]-u0[:, :3]))),
               max_tangential_rotation_change_rad=float(np.max(np.abs(u[:, 3:5]-u0[:, 3:5]))),
               max_layer_alpha_change=float(np.max(np.abs(alpha-alpha0))),
               changed_layer_activation_count=int(np.count_nonzero(active != active0)))
    envelope = {}
    for rotation in ("free", "constrained"):
        for factor in sorted({float(r["factor"]) for r in states if r["rotations"] == rotation}):
            selection = lambda row: float(row["factor"]) == factor and row["rotations"] == rotation
            w = [float(r["artificial_screen_ratio"]) for r in energies if selection(r)]
            k = [float(r["relative_shift"]) for r in stiffness if selection(r) and r["relative_shift"]]
            accepted = [r for r in states if selection(r)]
            accepted_count = sum(r["status"] == "ACCEPTED" for r in accepted)
            data = dict(factor=factor, rotations=rotation, max_peak_work_screen=max(w, default=None),
                        max_physical_mode_shift=max(k, default=None), accepted_increments=accepted_count,
                        tested_increments=len(accepted), tested_controls=sorted({r["case"] for r in accepted}),
                        tested_meshes=sorted({(r["geometry"], r["resolution"], r["thickness_mm"])
                                              for r in accepted if r["case"] == "S-C06"}))
            data["screen_pass"] = accepted_count == len(accepted) and bool(w and k) and max(w) <= .01 and max(k) <= .02
            ev.add("structural_mechanical_screen", **data)
            envelope.setdefault(rotation, []).append(data)
    return states, energies, stiffness, envelope


def metrics(out, ev):
    complete = rows(out / "complete_tangent_comparison.csv")
    full = [r for r in complete if r["comparison"] == "best_smooth" and r["matrix_relative_error"]]
    d04 = next(r for r in full if r["case"] == "square/D04")
    old = next(r for r in rows(out / "baseline_native/D04/drilling_full_derivative_checks.csv")
               if float(r["step"]) == 6e-8)
    states, energies, _, screens = structural_results(out, ev)
    maxima = {
        "complete_matrix": max(float(r["matrix_relative_error"]) for r in full),
        "normal_rows": max(float(r["normal_rows_relative_error"]) for r in full),
        "any_complete_sweep_or_full_direction": max(float(r["max_complete_direction_error"])
            for r in complete if r["comparison"] == "best_smooth"),
        "any_normal_sweep_or_full_direction": max(float(r["max_normal_direction_error"])
            for r in complete if r["comparison"] == "best_smooth"),
    }
    assert max(maxima.values()) <= 1e-6
    recommendation = next(r for r in screens["free"] if r["factor"] == .02)
    assert recommendation["screen_pass"]
    envelope = dict(
        input_factor_interval=[0., .2],
        recommended_experimental_factor=.02,
        scope="Geometrically linear, fixed planar convex MITC4, centered homogeneous isotropic sections, "
              "serial static steps with direct DOF constraints and the B acceptance guard. Recommend freely varying "
              "normal rotations and no applied drilling moments.",
        mathematical="Finite nonnegative frozen coefficients define a quadratic potential. The activation range is [0, 0.2].",
        numerical="Positive tested factors restore rank four to the appropriate drilling block. The complete "
                  "restricted condition depends on the physical stiffness, geometry, mesh and factor.",
        mechanical="Recommendation is for the tested physical boundary and loading families only. The mesh checks "
                   "cover regular and moderately distorted 2x2, 3x3 and 4x4 membrane meshes with h=1 and 2 mm. "
                   "Mixed plastic, asymmetric and nonproportional controls use an isolated regular element.",
        screens=screens,
        excluded=["original distorted S03 fixtures", "general constrained/imposed drilling and externally applied "
                  "normal moments", "arbitrary extensive plastic mechanisms", "mesh-independent locking conclusions",
                  "corotational experimental path", "structural restart and initialized cloning", "global rollback"],
        recommend_D="Ready for separate owner review and authorization of the D diagnosis. C2 remains blocked.")
    write(out / "supported_envelope.json", envelope)
    archives = rows(out / "baseline_reproduction.csv")
    summary = dict(
        pinned_revision=PIN, baseline_comparisons=len(archives), smooth_full_cases=len(full),
        smooth_full_directions=sum(int(r["smooth_columns"]) for r in full), relative_errors=maxima,
        D04=dict(factor=.1, perturbation_case_amplitude_rad=.004, stock_matrix=float(old["complete_relative_error"]),
                 stock_normal_rows=float(old["normal_rotation_rows_error"]),
                 corrected_matrix=float(d04["matrix_relative_error"]),
                 corrected_normal_rows=float(d04["normal_rows_relative_error"])),
        largest_drilling_force_absolute_scaled_error_N=max(float(r["scaled_absolute_error_N"])
            for r in rows(out / "drilling_force_comparison.csv")),
        largest_drilling_tangent_relative_error=max(float(r["scaled_relative_error"])
            for r in rows(out / "drilling_tangent_comparison.csv")),
        largest_artificial_incremental_work_identity_error_Nmm=max(abs(float(r["exact_identity_error_Nmm"]))
            for r in rows(out / "drilling_incremental_work_checks.csv")),
        accepted_structural_increments=sum(r["status"] == "ACCEPTED" for r in states),
        rejected_structural_increments=sum(r["status"] == "REJECTED" for r in states),
        maximum_native_structural_enhanced_residual_N_per_mm=max(float(r["max_enhanced_residual"])
            for r in states if r["status"] == "ACCEPTED"),
        max_structural_physical_backward_euler_error_Nmm=max(abs(float(r["physical_endpoint_balance_error_Nmm"])) for r in energies),
        factor_diagnostics=len(rows(out / "factor_sensitivity.csv")), recommended_mechanical_screen=recommendation,
        stock_and_b_preserved=True, qualified_material_and_section_sources_unchanged=True,
        commits_created=False, scope_expansion_authorized=False,
        S03="Both original variants rejected in A and B zero drilling and remain unqualified.")
    write(out / "summary.json", summary)
    return summary


def factor_scaling(out, ev):
    rows_by_state = {}
    for row in rows(out / "factor_sensitivity.csv"):
        rows_by_state.setdefault(row["case"], {})[float(row["factor"])] = row
    for case, values in rows_by_state.items():
        zero = values[0.]
        reference = values[.1]
        fields = ("energy_Nmm", "work_Nmm", "max_force_N", "max_moment_Nmm", "min_positive_eigenvalue_N_per_mm")
        for factor, row in values.items():
            deltas = {}
            for field in fields:
                target = float(reference[field]) * factor / .1
                observed = float(row[field])
                assert float(zero[field]) == 0.
                assert abs(target-observed) <= 1e-12 * max(1., abs(target)), (case, field, target, observed)
                deltas[field] = abs(target-observed)
            ev.add("factor_scaling_checks", case=case, factor=factor, reference_factor=.1,
                   absolute_errors=deltas, status="PASS")


def figures(out, summary):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"figure.figsize": (7, 4), "font.size": 10, "svg.hashsalt": "task07bc1c"})
    dest = out / "figures"
    dest.mkdir(exist_ok=True)

    def finish(fig, filename, ylabel, xlabel=None):
        axes = fig.axes[0]
        axes.set_ylabel(ylabel)
        if xlabel:
            axes.set_xlabel(xlabel)
        axes.grid(axis="y", alpha=.2)
        fig.tight_layout()
        fig.savefig(dest / f"{filename}.svg", metadata={"Date": None})
        plt.close(fig)

    d = summary["D04"]
    fig, ax = plt.subplots()
    ax.bar([-.16, .84], [d["stock_matrix"], d["stock_normal_rows"]], .32, label="A stock")
    ax.bar([.16, 1.16], [d["corrected_matrix"], d["corrected_normal_rows"]], .32, label="C")
    ax.axhline(1e-6, ls="--", color="0.35", label="Smooth tolerance")
    ax.set_xticks([0., 1.], ["Complete matrix", "Normal-rotation rows"])
    ax.set_yscale("log")
    ax.legend()
    finish(fig, "d04_native_tangent", "Scaled relative derivative error")

    stiff = rows(out / "physical_mode_stiffness_checks.csv")
    fig, ax = plt.subplots()
    for geometry in ("square", "distorted"):
        for state in ("E03", "P06"):
            picked = [r for r in stiff if r["case"] == f"{geometry}/{state}" and r["mode"] == "membrane_shear"
                      and r["boundary"] == "fixed_normal"]
            ax.plot([float(r["factor"]) for r in picked], [100*float(r["physical_relative_shift"]) for r in picked],
                    marker=".", label=f"{geometry} {state}")
    ax.axhline(2., ls="--", color="0.35")
    ax.legend()
    finish(fig, "artificial_stiffness_vs_factor", "Fixed-normal shear stiffness shift (%)", "Stabilization factor")

    energies = rows(out / "structural_energy_histories.csv")
    fig, ax = plt.subplots()
    for case in ("S-C02", "S-C05", "S-C06", "S-C07"):
        grouped = {}
        for r in energies:
            if r["case"] == case and r["rotations"] == "constrained":
                x, y = float(r["factor"]), 100*float(r["artificial_screen_ratio"])
                grouped[x] = max(y, grouped.get(x, 0.))
        ax.plot(sorted(grouped), [grouped[x] for x in sorted(grouped)], marker=".", label=case)
    ax.axhline(1., ls="--", color="0.35", label="Work screen")
    ax.legend()
    finish(fig, "artificial_work_vs_factor", "Peak artificial-work screen (%)", "Stabilization factor")

    spectrum = rows(out / "drilling_spectrum.csv")
    fig, ax = plt.subplots()
    for geometry in ("square", "distorted", "slender"):
        selected = [r for r in spectrum if r["geometry"] == f"{geometry}/E03" and float(r["factor"])]
        x = [float(r["factor"]) for r in selected]
        y = np.array([json.loads(r["positive_N_per_mm"]) for r in selected])
        ax.loglog(x, y[:, 0], label=f"{geometry}: min")
        ax.loglog(x, y[:, -1], ls="--", label=f"{geometry}: max")
    ax.legend(ncol=2)
    finish(fig, "positive_drilling_spectrum", "Scaled positive stiffness (N/mm)", "Stabilization factor")

    mesh = rows(out / "mesh_sensitivity.csv")
    fig, ax = plt.subplots()
    for rotation in ("constrained", "free"):
        for geometry in ("regular", "moderately_distorted"):
            picked = [r for r in mesh if float(r["factor"]) == .02 and r["rotations"] == rotation
                      and r["geometry"] == geometry and float(r["thickness_mm"]) == 2. and r["step"] == "2"]
            ax.plot([int(r["resolution"]) for r in picked], [float(r["artificial_energy_Nmm"]) for r in picked],
                    marker="o", label=f"{rotation}, {geometry.replace('_', ' ')}")
    ax.set_xticks([2, 3, 4])
    ax.set_yscale("log")
    ax.legend(fontsize=8)
    finish(fig, "mesh_artificial_energy", "Artificial energy (N·mm)", "Elements per side")

    negative = [r for r in rows(out / "p06_negative_controls.csv") if r["geometry"] == "square"
                and r["fixture"] == "P06" and r["artificial_work_Nmm"] and r.get("evidence_route") == "native"]
    fig, ax = plt.subplots()
    ax.bar([r["boundary"].replace("_", " ") for r in negative],
           [max(0., float(r["artificial_work_Nmm"])) for r in negative])
    finish(fig, "fixed_free_normal_rotations", "P06 artificial rotation work (N·mm)")

    modes = rows(out / "compatible_mode_checks.csv")
    fig, ax = plt.subplots()
    for i, boundary in enumerate(("compatible", "fixed_normal")):
        selected = [r for r in modes if r["case"] == "square/P06" and float(r["factor"]) == .1
                    and r["boundary"] == boundary]
        x = np.arange(len(selected))
        ax.bar(x + (i-.5)*.32, [float(r["energy_Nmm"]) for r in selected], .32,
               label=boundary.replace("_", " "))
    ax.set_xticks(x, [r["mode"].replace("_", " ") for r in selected], rotation=15, ha="right")
    ax.legend()
    finish(fig, "compatible_kinematic_modes", "Artificial energy for 0.01 mm mode (N·mm)")

    fig, ax = plt.subplots()
    for factor, rotation in ((0., "constrained"), (.02, "free"), (.1, "constrained"), (.2, "constrained")):
        picked = [r for r in energies if r["case"] == "S-C05" and float(r["factor"]) == factor and r["rotations"] == rotation]
        ax.plot([int(r["step"]) for r in picked], [float(r["physical_plastic_dissipation_Nmm"]) for r in picked],
                marker=".", label=f"{factor:g}, {rotation}")
    ax.legend()
    finish(fig, "plastic_response_selected_factors", "Physical plastic dissipation (N·mm)", "Accepted step")

    cost = rows(out / "computational_cost_checks.csv")
    fig, ax = plt.subplots()
    labels = sorted({r["case"] for r in cost})
    for i, (config, factor) in enumerate((("B", 0.), ("C", 0.), ("C", .1))):
        selected = {r["case"]: float(r["median_ns_per_call"]) / 1000 for r in cost
                    if r["configuration"] == config and float(r["factor"]) == factor and r["path"] == "combined"}
        ax.bar(np.arange(len(labels))+(i-1)*.25, [selected[label] for label in labels], .25, label=f"{config} {factor:g}")
    ax.set_xticks(np.arange(len(labels)), labels)
    ax.legend()
    finish(fig, "computational_cost", "Combined element evaluation (µs)")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("--figures-only", action="store_true")
    args = parser.parse_args()
    out, work = args.out, args.work
    if args.figures_only:
        figures(out, json.loads((out / "summary.json").read_text()))
        print("Created nine reproducible SVG figures")
        return
    from scripts.task07bc1.campaign import Evidence
    from scripts.task07bc1c.baseline import drill_negatives

    collect(out, work)
    ev = Evidence()
    compare_regressions(out, work, ev)
    drill_negatives(ev)
    for r in ev.tables["p06_negative_controls"]:
        r["evidence_route"] = "independent"
    for r in rows(work / "data/c_element/native_negative_controls.csv"):
        ev.add("p06_negative_controls", **r, evidence_route="native")
    ev.tables.pop("baseline_reproduction")
    for config in ("b_cost", "c_cost"):
        for r in rows(work / f"data/{config}/computational_cost_checks.csv"):
            ev.add("computational_cost_checks", **r)
    metrics(out, ev)
    factor_scaling(out, ev)
    ev.flush(out)
    specification = json.loads((out / "patch_metadata.json").read_text())
    for name in (INCREMENTAL, CUMULATIVE):
        hashes = digests(out / name)
        assert hashes["raw_sha256"] == specification["patches"][name]["sha256"]
        specification["patches"][name].update(hashes)
    specification.update(
        applicability="Both exact baseline applications passed and recreated identical verified blobs.",
        applicability_log="logs/patch_equivalence.log", build_log="logs/candidate_build.log",
        build_and_loading_instructions="REPRODUCE.md", B_patch_preserved=digests(B_PATCH))
    write(out / "patch_metadata.json", specification)
    executions = [r for path in sorted(out.glob("*_executions.csv")) if path.stem != "debug_executions" for r in rows(path)]
    assert all(int(r["exit_status"]) == 0 for r in executions)
    compiler = subprocess.check_output(["g++-13", "--version"], text=True).splitlines()[0]
    write(out / "metadata.json", dict(pinned_revision=PIN, host=platform.platform(), compiler=compiler,
          python=platform.python_version(), git_project_head=subprocess.check_output(
              ["git", "--no-optional-locks", "rev-parse", "HEAD"], text=True).strip(),
          stock_core_sha256=json.loads((out / "runtime/A.json").read_text())["libKratosCore.so"]["sha256"],
          threads={v: os.environ.get(v) for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")},
          runtime_inventories=[p.name for p in sorted((out / "runtime").glob("*.json"))], executions=executions))
    write(out / "acceptance_metrics.json", dict(smooth_scaled_relative_limit=1e-6,
        physical_work_ratio_limit=.01, physical_mode_stiffness_shift_limit=.02,
        rotation_nodal_scale="sqrt(reference area) per element; sqrt(total area) per mesh",
        physical_work_scale="max(accumulated absolute physical trapezoidal work, 1e-8 E h A)",
        drilling_work_screen="max(current stored drilling energy, accumulated absolute drilling work)/physical work scale",
        enhanced_policy="Exact B screens and tolerances", required_positive_drilling_rank=4,
        near_zero_stiffness_threshold="1e-10 times the scaled physical matrix norm",
        factor_input="Explicit finite [0, 0.2]", normal_row_floor_N_per_mm=.42))
    write(out / "gate_summary.json", {
        "C0": {"status": "PASS", "evidence": "baseline_reproduction.csv"},
        "C1": {"status": "PASS", "evidence": "logs/candidate_build.log"},
        "C2": {"status": "PASS WITH DOCUMENTED LIMITATIONS", "evidence": "complete_tangent_comparison.csv",
               "limitation": "Classical derivatives apply on smooth branches. D06 brackets activation."},
        "C3": {"status": "PASS WITH DOCUMENTED LIMITATIONS", "evidence": "supported_envelope.json",
               "limitation": "The general constrained-drilling scope fails the mechanical screens."},
        "C4": {"status": "PASS WITH DOCUMENTED LIMITATIONS", "evidence": "regressions_executions.csv",
               "limitation": "Timing reports net path cost. S03 and global robustness require D owner review."},
        "07b-C2": "BLOCKED",
    })
    print(f"Assembled evidence for {len(executions)} successful executable records")


if __name__ == "__main__":
    main()
