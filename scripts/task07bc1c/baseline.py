"""Reproduce the exact archived drilling sensitivities and native A/B controls."""

import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np

from scripts.task07bb import native as N
from scripts.task07bb.portable import write
from scripts.task07bc1.campaign import Evidence
from scripts.task07bc1.drilling import native_pair, reference
from scripts.task07bc1.fixtures import nodes, targets
from scripts.task07bc1.operators import Operators
from scripts.task07bc1a.replicas import mode
from scripts.task07bc1c.oracle import coefficients, response

ROOT = Path("results")
A = ROOT / "mitc4_consistency_audit"
B = ROOT / "mitc4_eas_local_equilibrium"
C1 = ROOT / "five_component_element_qualification"
S03 = ("S03_coupled_bending_shear", "S03_subdivided")


def rows(path):
    with path.open(newline="", encoding="utf-8-sig") as file:
        return list(csv.DictReader(file))


def reproduce(ev, case, metric, archived, observed, log):
    if isinstance(archived, str) or isinstance(observed, str):
        assert observed == archived, (case, metric, observed, archived)
    else:
        assert math.isclose(observed, archived, rel_tol=2e-8, abs_tol=5e-12), (
            case, metric, observed, archived)
    ev.add("baseline_reproduction", case=case, metric=metric, archived=archived,
           reproduced=observed, status="REPRODUCED", log=f"logs/{log}.log")


def drill_negatives(ev):
    inputs = json.loads((A / "replica_inputs.json").read_text())["drilling"]
    energies = {(r["geometry"], r["fixture"]): r for r in rows(A / "drilling_energy_checks.csv")
                if r["candidate"] == "reference_elastic_C1"}
    stiffness = {(r["geometry"], r["fixture"]): r for r in rows(A / "drilling_candidate_comparison.csv")
                 if r["candidate"] == "reference_elastic_C1"}
    for geometry, case in (("square", "P06"), ("distorted", "P06"), ("square", "E03")):
        ops = Operators(nodes(geometry))
        data = inputs[f"{geometry}/{case}"]
        prefix, u = np.asarray(data["prefix"]), np.asarray(data["u"])
        _, pure = targets(ops, case)
        ref, accepted = reference(ops, prefix)
        _, base, _ = ref.solve(u, accepted)
        physical_work = abs(float(pure @ base.ru))
        for boundary, target in (("imposed_rotation", u), ("compatible", pure),
                                 ("free_stationary", ops.zero_drill(u))):
            energy, _, _ = response(ops, target, 0.1)
            ratio = energy / physical_work
            ev.add("p06_negative_controls", geometry=geometry, fixture=case, boundary=boundary,
                   artificial_work_Nmm=energy, historical_physical_work_scale_Nmm=physical_work,
                   artificial_work_ratio=ratio, diagnostic_factor=0.1)
            if boundary == "imposed_rotation":
                prior = energies[geometry, case]
                reproduce(ev, f"{geometry}/{case}", "rotation_work_ratio",
                          float(prior["rotation_work_ratio"]), ratio, "original_drilling_replica")
        for fixed in (True, False):
            direction = mode(ops, "membrane_shear", fixed)
            _, _, kd = response(ops, u, 0.1)
            physical = float(direction @ base.schur() @ direction)
            artificial = float(direction @ kd @ direction)
            ev.add("p06_negative_controls", geometry=geometry, fixture=case,
                   boundary="fixed_rz" if fixed else "compatible_shear",
                   physical_mode_stiffness_N_per_mm=physical,
                   artificial_mode_stiffness_N_per_mm=artificial, shear_shift=artificial/physical,
                   diagnostic_factor=0.1)
            if fixed:
                reproduce(ev, f"{geometry}/{case}", "membrane_shear_fixed_rz_change",
                          float(stiffness[geometry, case]["membrane_shear_fixed_rz_change"]),
                          artificial/physical, "original_drilling_replica")


def native_baselines(ev, work):
    name = "drilling_full_derivative_checks.csv"
    old = rows(A / "native/D04" / name)
    new = rows(work / "baseline/D04" / name)
    for expected, observed in zip(old, new, strict=True):
        for key in ("complete_relative_error", "normal_rotation_rows_error"):
            reproduce(ev, "D04", f"{key}@{observed['step']}", float(expected[key]),
                      float(observed[key]), "a_d04")

    xy = nodes("square")
    ops = Operators(xy)
    prefix, virgin = targets(ops, "E03")
    matrix, _, _, _ = native_pair(xy, ops, prefix, virgin)
    bases = np.array([np.outer(row, row).ravel() for row in ops.drill]).T
    observed = np.linalg.lstsq(bases, matrix.ravel(), rcond=None)[0]
    old_d01 = next(r for r in rows(C1 / "drilling_frozen_coefficient_checks.csv") if r["case"] == "D01")
    for i, (actual, archived, theoretical) in enumerate(zip(
            observed, json.loads(old_d01["recovered_native_coefficients"]), coefficients(ops, 0.1), strict=True)):
        reproduce(ev, "D01", f"point_{i + 1}_coefficient_Nmm", archived, actual, "original_drilling_replica")
        np.testing.assert_allclose(actual, theoretical, rtol=2e-13)
    b_data = work / "data"
    old = next(r for r in rows(B / "free_dof_solver_controls.csv") if r["case"] == "S01_elastic")
    new = next(r for r in rows(b_data / "b_solver/free_dof_solver_controls.csv") if r["case"] == "S01_elastic")
    for key in ("enhanced_residual", "final_free_residual", "target_error", "total_iterations"):
        reproduce(ev, "B/S01", key, float(old[key]), float(new[key]), "b_solver")
    for case in ("P05", "P06"):
        name = "condensed_tangent_comparison.csv"
        old = next(r for r in rows(B / name) if r["case"] == f"square/{case}")
        new = rows(b_data / f"b_{case.lower()}" / name)[0]
        for key in ("reference_relative_error", "max_best_fd_error", "smooth_directions"):
            reproduce(ev, f"B/{case}", key, float(old[key]), float(new[key]), f"b_{case.lower()}")
        np.testing.assert_allclose(json.loads(new["native_tangent"]), json.loads(old["native_tangent"]),
                                   rtol=2e-8, atol=1e-8)
    s03 = {}
    summary = json.loads((b_data / "b_solver/solver_summary.json").read_text())
    old_summary = json.loads((B / "solver_summary.json").read_text())
    for case in S03:
        original = json.loads((work / f"baseline/{case}/solver_campaign_summary.json").read_text())[case]
        expected = json.loads((A / f"native/{case}/solver_campaign_summary.json").read_text())[case]
        corrected = summary[case]
        assert original == expected == {"status": "UNACCEPTED_STEP", "finalizations": 0}
        assert corrected == old_summary[case] == {"status": "REJECTED", "accepted_finalizations": 0, "outputs": 0}
        for key, baseline in (("A", original), ("B", corrected)):
            log = f"a_{case}" if key == "A" else "b_solver"
            for metric, value in baseline.items():
                reproduce(ev, f"{key}/{case}", metric, value, value, log)
        s03[case] = dict(original_A=original, corrected_B_zero_drilling=corrected,
                         qualification="UNQUALIFIED", equilibrium_existence="UNRESOLVED",
                         assigned_to="C1.1-D", positive_drilling_replay="not used")
    return s03


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    ev = Evidence()
    s03 = native_baselines(ev, args.work)
    drill_negatives(ev)
    ev.flush(args.out)
    write(args.out / "s03_diagnostic_status.json", s03)
    print(f"Reproduced {len(ev.tables['baseline_reproduction'])} archived checks")


if __name__ == "__main__":
    main()
