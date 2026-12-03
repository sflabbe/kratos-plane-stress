"""Verify the native fixed-target assembly against the existing independent C1 maps."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
from time import perf_counter

import numpy as np

from scripts.task07bb import native as N
from scripts.task07bb.portable import write
from scripts.task07bc1.campaign import Evidence, commit_comparison, tension_blocks
from scripts.task07bc1.fixtures import CASES, GEOMETRIES, nodes, targets
from scripts.task07bc1.native_element import NativeElement
from scripts.task07bc1.operators import Operators, nodal_target
from scripts.task07bc1.reference import (
    FD_FLOOR, RELATIVE, STEPS, Reference, enhanced_scale, force_scale, norm, relative,
)
from scripts.task07bc1b.native import LocalElement, record_trial


def fingerprint(native):
    history = native.dump().split('"ConstitutiveLawVector"\n', 1)[1]
    return hashlib.sha256(history.encode()).hexdigest()


def codes(ref, strain):
    return tuple(flag for _, _, flag in ref.responses(strain, True))


def accept(ev, case, stage, native, ref, expected, alpha):
    trial = native.trial()
    before = native.state()["A1"]
    native.authorize()
    assert commit_comparison(native, ref, expected, ev, case, stage, alpha)
    after = native.state()["A1"]
    assert np.array_equal(after, trial["alpha"])
    assert native.trial() is None
    ev.add("accepted_target_checks", case=case, stage=stage, previous_alpha=before,
           accepted_alpha=after, actual_target=native.target(), generation=int(trial["status"][11])+1,
           residual=trial["status"][0], rho=trial["status"][3], status="PASS")


def finite_differences(ev, key, native, ref, ops, target, tangent, branches, full):
    directions = list(enumerate(np.eye(24)))
    directions += [(label, v/norm(v)) for label, v in
                   (("mixed_a", np.sin(np.arange(24)+1)), ("mixed_b", np.cos(2*np.arange(24)+1)))]
    best = {}
    for column, direction in directions:
        for step in STEPS if full else STEPS[1:4]:
            values = []
            for sign in (-1, 1):
                native.set_target(target + sign*step*direction/ops.scale)
                rhs = native.rhs()
                trial = native.trial()
                assert trial["status"][3] <= 1
                values.append((rhs, codes(ref, trial["strains"]), trial["status"][0]))
            lo, hi = values
            smooth = lo[1] == branches == hi[1]
            row = dict(case=key, column=column, perturbation=step,
                       status="SMOOTH" if smooth else "BRANCH_TRANSITION",
                       lower_residual=lo[2], upper_residual=hi[2])
            ev.add("tangent_branch_coverage", **row, base_branches=branches,
                   lower_branches=lo[1], upper_branches=hi[1])
            if smooth:
                measured = (lo[0]-hi[0])/(2*step*ops.scale)
                expected = tangent @ direction
                error = relative(measured, expected, FD_FLOOR)
                row.update(scaled_error=error, finite_difference=measured, analytical=expected)
                best[column] = min(best.get(column, float("inf")), error)
            ev.add("condensed_fd_columns", **row)
    return best, len(directions)


def independent_oracle(ev, key, ops, prefix, target, reference):
    oracle = Reference(ops, route="constrained")
    alpha = np.zeros(5)
    for u in prefix:
        alpha, block, _ = oracle.solve(u, alpha)
        oracle.commit_strains(block.strain)
    alpha, block, _ = oracle.solve(target, alpha)
    error = relative(tension_blocks(ops, block.schur()), tension_blocks(ops, reference.schur()), FD_FLOOR)
    ev.add("independent_section_integration", case=key, route="constrained", alpha=alpha,
           max_resultant_error=N.absmax(block.stress-reference.stress),
           max_strain_error=N.absmax(block.strain-reference.strain), scaled_schur_error=error,
           branch_match=block.branches == reference.branches)
    assert error <= RELATIVE


def evaluate(ev, geom, case, prefix=None, target=None, fd=True):
    key = f"{geom}/{case}"
    ops = Operators(nodes(geom))
    if target is None:
        prefix, target = targets(ops, case)
    native = LocalElement(nodes(geom))
    ref = Reference(ops)
    alpha = np.zeros(5)
    for i, u in enumerate(prefix, 1):
        native.begin()
        native.set_target(u)
        native.system()
        alpha, expected, _ = ref.solve(u, alpha)
        accept(ev, key, f"prefix_{i}", native, ref, expected.strain, alpha)
    native.begin()
    native.set_target(target)
    fingerprint_before = fingerprint(native)
    accepted_before = native.state()["A1"]
    K, rhs = native.system()
    trial = native.trial()
    status = trial["status"]
    alpha, expected, reference_history = ref.solve(target, alpha)
    actual = ref.assemble(target, trial["alpha"], True)
    assert actual.branches == expected.branches
    strain_error = N.absmax((trial["strains"]-expected.strain)*N.SCALE)
    stress_error = N.absmax(trial["stresses"]-expected.stress)
    force_error = norm((rhs+expected.ru)/ops.scale)
    scaled_native_tangent = tension_blocks(ops, K)
    tangent_error = relative(scaled_native_tangent, tension_blocks(ops, expected.schur()), FD_FLOOR)
    assert abs(status[0]-norm(actual.ra)) <= 1e-11
    assert abs(status[1]-enhanced_scale(ops)) <= 1e-11
    assert status[3] <= 1 and tangent_error <= RELATIVE
    assert strain_error <= 5e-12 and stress_error <= 1e-4 and force_error <= 1e-9*force_scale(ops)
    ev.add("local_equilibrium_checks", case=key, status="PASS", native_alpha=trial["alpha"],
           reference_alpha=alpha, reference_residual=norm(expected.ra), native_residual=status[0],
           dimensional_tolerance=status[2], rho=status[3], local_corrections=int(status[4]),
           reference_states=len(reference_history), native_branches=actual.branches)
    ev.add("section_strain_comparison", case=key, max_scaled_strain_error=strain_error,
           max_resultant_error=stress_error, native_strain=trial["strains"], reference_strain=expected.strain,
           native_resultant=trial["stresses"], reference_resultant=expected.stress)
    ev.add("reduced_residual_comparison", case=key, scaled_error=force_error,
           native_internal_force=-rhs, reference_internal_force=expected.ru)
    record_trial(ev, key, "target", trial)

    du = np.sin(np.arange(24)+1.0)/ops.scale
    da = -np.linalg.solve(actual.haa, actual.kau @ du)
    work = np.sum(ops.weights[:, None]*trial["stresses"]*
                  (np.einsum("jmk,k->jm", ops.B, du)+np.einsum("jmk,k->jm", ops.G, da)))
    reduced = -rhs @ du
    enhanced_bound = status[2]*norm(da)
    assert abs(work-reduced) <= enhanced_bound + 1e-10*max(1.0, abs(reduced))
    ev.add("virtual_work_checks", case=key, integrated_work=work, reduced_work=reduced,
           enhanced_work=actual.ra@da, enhanced_bound=enhanced_bound, status="PASS")

    if geom == "square" and case in {"E02", "P03", "P05", "P06", "U01"}:
        alt, _, hist = ref.solve(target, accepted_before + ops.length**2 *
                                 np.array([.0002, -.0001, .0003, -.0002, .00015]))
        alternate_error = N.absmax(ops.G @ (alt-alpha))
        ev.add("alternate_seed_checks", case=key, start=hist[0][0], native_seed=accepted_before,
               equilibrium_alpha=alt, max_enhanced_strain_difference=alternate_error)
        assert alternate_error <= 5e-12
        independent_oracle(ev, key, ops, prefix, target, expected)

    if fd:
        best, required = finite_differences(ev, key, native, ref, ops, target, scaled_native_tangent,
                                            expected.branches, geom == "square")
        passing = len(best) == required and max(best.values()) <= RELATIVE
        ev.add("condensed_tangent_comparison", case=key, reference_relative_error=tangent_error,
               max_best_fd_error=max(best.values(), default=None), smooth_directions=len(best),
               required_directions=required, excluded=[i for i in range(24) if i not in best],
               status="PASS" if passing else "FAIL", native_tangent=K, reference_tangent=expected.schur())
        assert passing, (key, best, required)
    assert fingerprint(native) == fingerprint_before
    assert np.array_equal(native.state()["A1"], accepted_before)
    ev.add("trial_state_ownership_checks", case=key, status="PASS", committed_sha256=fingerprint_before,
           committed_alpha=accepted_before, successful_trial_alpha=trial["alpha"])
    native.set_target(target)
    native.system()
    accept(ev, key, "target", native, ref, expected.strain, alpha)
    print(f"{key}: rho={status[3]:.6g}, corrections={int(status[4])}, Schur error={tangent_error:.6g}",
          flush=True)
    return status


def rank_controls(ev, stabilization=0.0):
    xy = nodes("square")
    ops = Operators(xy)
    ref = Reference(ops)
    virgin = ref.assemble(np.zeros(24), np.zeros(5))
    scale = 1/np.sqrt(virgin.haa.diagonal())
    ey = (0.5-N.NU)*N.FY/(N.E*np.sqrt(.75))
    for offset in (1e-4, 1e-5, 1e-6, 1e-8, 0.):
        target = nodal_target(ops, ex=.003, ey=ey+offset)
        block = ref.assemble(target, np.zeros(5))
        singular = np.linalg.svd(block.haa*np.outer(scale, scale), compute_uv=False)
        rank = int(np.sum(singular > 1e-10*singular[0]))
        native = LocalElement(xy, stabilization)
        native.begin()
        native.set_target(target)
        eligible = rank == 5 and 5*np.finfo(float).eps*singular[0]/singular[-1] <= 1e-7
        row = dict(offset=offset, reference_rank=rank, reference_sigma=singular,
                   reference_condition=singular[0]/singular[-1], expected_eligible=eligible)
        try:
            native.system()
        except RuntimeError as error:
            pattern = r"singular values \[5\]\(([^)]+)\), rank (\d+), condition ([^,]+)"
            match = re.search(pattern, str(error))
            if match:
                row.update(native_sigma=[float(x) for x in match[1].split(",")],
                           native_rank=int(match[2]), native_condition=float(match[3]))
            status = "REJECTED"
            row.update(reason=str(error), factored=False, native_residual=None)
            assert not eligible and native.trial() is None and match, str(error)
        else:
            trial = native.trial()
            vals = trial["status"]
            status = "ELIGIBLE"
            row.update(native_sigma=vals[14:19], native_rank=int(vals[7]), native_condition=vals[8],
                       factored=bool(vals[9]), backward_errors=vals[19:], native_residual=vals[0])
            assert eligible and vals[7] == rank and vals[3] <= 1
            np.testing.assert_allclose(vals[14:19], singular, rtol=3e-6, atol=1e-13)
        ev.add("enhanced_rank_rejection_checks", **row, status=status)
        print(f"R03 offset {offset:g}: {status}, reference rank={rank}", flush=True)


def replicas(ev):
    directory = Path("results/mitc4_consistency_audit")
    archived = json.loads((directory/"replica_inputs.json").read_text())["eas"]
    with (directory/"eas_update_replica_checks.csv").open(newline="") as file:
        b1 = {r["case"]: r for r in csv.DictReader(file) if r["route"] == "assembly_reference"}
    for case in ("partial_membrane_plastic", "mixed_membrane_shear_plastic", "nonproportional"):
        data = archived[case]
        status = evaluate(ev, "square", case, [np.array(u) for u in data["prefix"]],
                          np.array(data["target_u"]), fd=False)
        ev.add("b1_b2_comparison", case=case, archived_b1_residual=float(b1[case]["residual_after"]),
               b2_native_residual=status[0], b2_corrections=int(status[4]))
        assert status[4] > 1
    _, bend = targets(Operators(nodes("square")), "P05")
    evaluate(ev, "square", "reversal_and_reload", [bend, -0.75*bend], 0.9*bend, fd=False)


def cost(ev):
    for geom, case in (("square", "E01"), ("square", "P02"), ("square", "P05"),
                       ("square", "P06"), ("distorted", "P05")):
        ops = Operators(nodes(geom))
        prefix, target = targets(ops, case)
        for corrected, factory in ((False, NativeElement), (True, LocalElement)):
            native = factory(nodes(geom), 0.0)
            for u in prefix:
                native.begin()
                native.set_target(u)
                if corrected:
                    native.system()
                    native.authorize()
                else:
                    for _ in range(12):
                        native.system()
                        native.update()
                native.finalize()
            native.begin()
            native.set_target(target)
            native.system()
            start = perf_counter()
            for _ in range(200):
                native.system()
            elapsed = (perf_counter()-start)/200
            trial = native.trial()["status"] if corrected else None
            ev.add("computational_cost_checks", case=f"{geom}/{case}", corrected=corrected,
                   calls=200, seconds_per_call=elapsed, section_evaluations=int(trial[5]) if corrected else 4,
                   local_corrections=int(trial[4]) if corrected else None,
                   globalization_evaluations=int(trial[6]-1) if corrected else None,
                   enhanced_rhs_solves=int(trial[4]+24) if corrected else None,
                   enhanced_factorizations=int(trial[6]) if corrected else None,
                   comparison="Same target and prescribed history. Stock assembly uses accepted alpha.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--group", choices=("element", "rank", "replicas", "cost"), default="element")
    parser.add_argument("--case")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    ev = Evidence()
    try:
        if args.group == "element":
            inputs = {}
            for geom in (("square",) if args.case else GEOMETRIES):
                inputs[geom] = {"coordinates": nodes(geom).tolist(), "targets": {}}
                for case in ((args.case,) if args.case else CASES if geom == "square" else ("E03", "P05")):
                    prefix, target = targets(Operators(nodes(geom)), case)
                    inputs[geom]["targets"][case] = dict(prefix=[u.tolist() for u in prefix], target=target.tolist())
                    evaluate(ev, geom, case, prefix, target)
            write(args.out/"element_inputs.json", inputs)
        elif args.group == "rank":
            rank_controls(ev)
        elif args.group == "replicas":
            replicas(ev)
        else:
            cost(ev)
    finally:
        if "accepted_layer_history_checks" in ev.tables:
            ev.tables["section_history_checks"] = ev.tables.pop("accepted_layer_history_checks")
        ev.flush(args.out)


if __name__ == "__main__":
    main()
