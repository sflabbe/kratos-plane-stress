"""Nonlinear MITC4 enhanced equilibrium, fixed-history derivatives and drilling."""

import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path

import numpy as np

from scripts.task07bb import native as N
from scripts.task07bb.portable import write
from scripts.task07bc1.fixtures import CASES, GEOMETRIES, nodes, targets
from scripts.task07bc1.native_element import NativeElement
from scripts.task07bc1.operators import Operators, nodal_target
from scripts.task07bc1.reference import (
    DRILL_FACTOR, EQUILIBRIUM, FD_FLOOR, RANK, RELATIVE, STEPS, EquilibriumError,
    Reference, coefficient, drilling, enhanced_scale, force_scale, norm, relative,
)


def jsonvalue(value):
    if isinstance(value, (np.ndarray, np.generic)):
        return value.tolist()
    raise TypeError(type(value))


class Evidence:
    def __init__(self):
        self.tables = defaultdict(list)

    def add(self, table, **row):
        self.tables[table].append(row)

    def flush(self, out):
        for name, rows in self.tables.items():
            columns = list(dict.fromkeys(key for row in rows for key in row))
            with (out / f"{name}.csv").open("w", newline="", encoding="utf-8") as file:
                writer = csv.DictWriter(file, columns, lineterminator="\n")
                writer.writeheader()
                for row in rows:
                    writer.writerow({key: json.dumps(val, default=jsonvalue, allow_nan=False)
                                     if isinstance(val, (list, tuple, np.ndarray, dict)) else val
                                     for key, val in row.items()})


def tension_blocks(ops, K):
    return K / np.outer(ops.scale, ops.scale)


def update_observation(native, u, ops, ev, case, stage):
    """Drive the actual callbacks at fixed u as a separate verification experiment."""
    native.begin()
    native.set_target(u)
    for iteration in range(24):
        K, rhs = native.system()
        state = native.state()
        residual = norm(state["res"])
        if residual / enhanced_scale(ops) <= EQUILIBRIUM and norm(
                ops.rotation @ u - state["U0"]) <= 1e-14:
            return K, rhs, state, iteration, True
        native.update()
        after = native.state()
        du = ops.rotation @ u - state["U0"]
        expected = state["A0"] + state["Hinv"] @ (state["res"] - state["L"] @ du)
        ev.add("enhanced_iteration_history", case=case, stage=stage, iteration=iteration,
               enhanced_residual=residual, alpha_before=state["A0"], alpha_after=after["A0"],
               alpha_update_norm=norm(after["A0"]-state["A0"]), delta_u_local=du,
               callback_update_error=norm(after["A0"]-expected))
    K, rhs = native.system()
    return K, rhs, native.state(), 24, False


def commit_comparison(native, reference, expectation, ev, name, stage, alpha_expected=None,
                      finalize=True):
    if finalize:
        native.finalize()
    e = native.section_strains()
    actual_s, actual_p = native.layer_output()
    reference.commit_strains(expectation)
    expected = [s.committed() for s in reference.sections]
    errors = dict(
        strain_error=N.absmax((e - expectation) * [1, 1, 1, N.THICKNESS, N.THICKNESS,
                                                  N.THICKNESS, 1, 1]),
        stress_error=N.absmax(actual_s - np.array([s["layer_stress"] for s in expected])),
        plastic_error=N.absmax(actual_p - np.array([s["layer_plastic"] for s in expected])),
        alpha_error=N.absmax(native.section_output(N.LAYER_ALPHA) - reference.committed_alpha),
        dissipation_error=N.absmax(native.section_output(N.LAYER_DISSIPATION) -
                                   np.array([s["dissipation"] for s in expected])),
        thickness_strain_error=N.absmax(native.section_output(N.LAYER_THICKNESS) -
                                        np.array([s["thickness_strain"] for s in expected])),
        scaled_resultant_error=N.absmax(
            (native.section_output(N.SECTION_RESULTANT) -
             np.array([s["resultant"] for s in expected])) /
            [1, 1, 1, N.THICKNESS, N.THICKNESS, N.THICKNESS, 1, 1]),
    )
    passed = all(errors[k] <= limit for k, limit in zip(
        errors, (5e-12, 1e-4, 5e-12, 5e-12, 1e-8, 5e-12, 1e-4*N.THICKNESS), strict=True))
    ev.add("accepted_layer_history_checks", case=name, stage=stage,
           status="PASS" if passed else "FAIL", **errors, committed_strain=e,
           committed_alpha=native.section_output(N.LAYER_ALPHA), target_alpha=alpha_expected)
    return passed


def geometry_check(ops, xy, ev, name):
    observed_frame, observed_weights = NativeElement(xy, 0.).surface_geometry()
    frame_error = N.absmax(ops.frame-observed_frame)
    weight_error = N.absmax(ops.weights-observed_weights)
    pure_B = []
    for direction in np.eye(24)*1e-4:
        native = NativeElement(xy, 0.)
        native.begin()
        native.set_target(direction)
        native.finalize()
        pure_B.append(native.section_strains()/1e-4)
    native_B = np.moveaxis(np.asarray(pure_B), 0, -1)
    errors = np.max(np.abs(native_B-ops.B), axis=(0, 2))
    ev.add("element_operator_checks", geometry=name, reference_area=sum(ops.weights),
           center_det=ops.center_det, weights=ops.weights, native_weights=observed_weights,
           weights_absolute_error=weight_error, local_frame=ops.frame, native_frame=observed_frame,
           frame_absolute_error=frame_error,
           tying_rows=ops.tying, membrane_error=max(errors[:3]), bending_error=max(errors[3:6]),
           shear_error=max(errors[6:]), mode="independent reconstruction versus 24 native B probes",
           status="PASS" if max(max(errors), frame_error, weight_error/ops.length**2) < 5e-12
           else "FAIL")


def compare_at_state(ops, state, blocks, u, K, rhs):
    inverse = state["Hinv"]
    L = state["L"] @ ops.rotation
    h = np.linalg.solve(inverse, np.eye(5))
    native_kuu = K + L.T @ inverse @ L
    native_ru = -rhs - L.T @ inverse @ state["res"]
    diff = native_ru - blocks.ru
    if np.max(np.abs(state["res"] + blocks.ra)) > 1e-9 * enhanced_scale(ops):
        print("Observed enhanced residual exceeds the expected numerical roundoff", flush=True)
    a_scale = ops.length**2
    return dict(
        ru=native_ru, ra=-state["res"], max_force_error=N.absmax(diff.reshape(4, 6)[:, :3]),
        max_moment_error=N.absmax(diff.reshape(4, 6)[:, 3:]),
        internal_work_error=abs(float(diff @ u)),
        enhanced_residual_error=norm(state["res"] + blocks.ra),
        kuu_error=relative(tension_blocks(ops, native_kuu), tension_blocks(ops, blocks.kuu), FD_FLOOR),
        kua_error=relative(L.T/ops.scale[:, None]*a_scale,
                           blocks.kua/ops.scale[:, None]*a_scale, FD_FLOOR),
        kau_error=relative(L/ops.scale*a_scale, blocks.kau/ops.scale*a_scale, FD_FLOOR),
        haa_error=relative(h*a_scale**2, blocks.haa*a_scale**2, FD_FLOOR),
        rhs_error_scaled=relative(-rhs/ops.scale, blocks.condensed_force()/ops.scale,
                                  force_scale(ops)*1e-3),
    )


def dimensional_errors(values):
    return (N.absmax(values.reshape(4, 6)[:, :3]), N.absmax(values.reshape(4, 6)[:, 3:]))


def nullspace(ops, points, K, ev, case, mode):
    Ks = tension_blocks(ops, K)
    singular = np.linalg.svd(Ks, compute_uv=False)
    rbm = []
    for axis in np.eye(3):
        rbm.append(np.tile(np.r_[axis, [0, 0, 0]], 4))
        rbm.append(np.column_stack((np.cross(axis, points - points.mean(axis=0)),
                                    np.tile(axis, (4, 1)))).ravel())
    Q = np.linalg.qr(np.asarray(rbm).T * ops.scale[:, None])[0]
    rank = int(np.count_nonzero(singular > RANK*singular[0]))
    ev.add("element_nullspace_checks", case=case, mode=mode, singular_values=singular,
           rank=rank, nullity=24-rank,
           positive_subspace_condition=singular[0]/singular[rank-1],
           rigid_body_relative=norm(Ks@Q)/norm(Ks), symmetry=relative(Ks.T, Ks, FD_FLOOR))


def newton_row(ev, name, ops, alpha, base, history, route):
    singular = np.linalg.svd(base.haa, compute_uv=False)
    ev.add("enhanced_equilibrium_reference", case=name, route=route, status="PASS",
           initial_alpha=history[0][0], alpha=alpha, iterations=len(history)-1,
           residual=norm(base.ra), scaled_residual=norm(base.ra)/enhanced_scale(ops),
           residual_history=[r for _, r in history], alpha_history=[a for a, _ in history],
           branches=base.branches, condition=singular[0]/singular[-1], sigma_min=singular[-1])


def conditioning(ev, name, ops, u, alpha, blocks, initial):
    sv = np.linalg.svd(blocks.haa, compute_uv=False)
    eig = np.linalg.eigvalsh((blocks.haa+blocks.haa.T)/2)
    ds = np.linalg.solve(blocks.haa, blocks.kau)
    change = np.diag([1e-10, -1e-10, 1e-10, -1e-10, 1e-10])*sv[0]
    altered = blocks.kuu - blocks.kua @ np.linalg.solve(blocks.haa+change, blocks.kau)
    ev.add("enhanced_conditioning", case=name, eigenvalues=eig, singular_values=sv,
           normalized_singular_values=sv*ops.length**4,
           rank=int(np.count_nonzero(sv > RANK*sv[0])), condition=sv[0]/sv[-1],
           enhanced_residual=norm(blocks.ra), alpha_correction=norm(alpha-initial),
           enhanced_strain_correction=norm(ops.G@(alpha-initial)),
           max_membrane_shear_coupling=N.absmax(blocks.tangent[:, :3, 6:]),
           schur_correction=norm(tension_blocks(ops, blocks.kua @ ds)),
           scaled_sensitivity_to_H_perturbation=relative(tension_blocks(ops, altered),
                                                          tension_blocks(ops, blocks.schur()), FD_FLOOR),
           section_ranks=[int(np.linalg.matrix_rank(c, tol=RANK*norm(c))) for c in blocks.tangent])


def first_difference(ev, name, ops, ref, u, alpha, base, native_K, step, directions, full_drill):
    """Check all columns in one step and keep every rejected perturbation."""
    Ks = tension_blocks(ops, base.schur())
    native_scaled = tension_blocks(ops, native_K)
    k = coefficient(ops, base.tangent)
    derivatives, coefficient_gradient, frozen_derivatives = [], [], []
    all_smooth = True
    for label, direction in directions:
        du = step*ops.length*direction/ops.scale
        plus, minus = u+du, u-du
        try:
            ap, bp, _ = ref.solve(plus, alpha)
            am, bm, _ = ref.solve(minus, alpha)
        except (EquilibriumError, np.linalg.LinAlgError) as failure:
            ev.add("condensed_fd_columns", case=name, step=step, column=label,
                   status="EQUILIBRIUM_EXCLUDED", reason=str(failure))
            all_smooth = False
            continue
        smooth = bp.branches == base.branches == bm.branches
        all_smooth &= smooth
        ev.add("tangent_branch_coverage", case=name, step=step, column=label,
               status="SMOOTH" if smooth else "BRANCH_TRANSITION",
               base=base.branches, plus=bp.branches, minus=bm.branches,
               alpha_plus=ap, alpha_minus=am, max_enhanced_change=N.absmax(ops.G@(ap-am)))
        if not smooth:
            ev.add("condensed_fd_columns", case=name, step=step, column=label,
                   status="BRANCH_TRANSITION")
            continue
        denom = 2*step*ops.length
        fd = (bp.ru - bm.ru)/ops.scale/denom
        mathematical = Ks @ direction
        native = native_scaled @ direction
        error = relative(fd, mathematical, FD_FLOOR)
        native_error = relative(native, fd, FD_FLOOR)
        force, moment = dimensional_errors((fd - mathematical)*ops.scale)
        ev.add("condensed_fd_columns", case=name, step=step, column=label,
               status="PASS" if error <= RELATIVE else "FAIL", scaled_error=error,
               native_scaled_error=native_error, force_slope_error=force, moment_slope_error=moment,
               measured=fd, independent=mathematical, native=native)
        if isinstance(label, str):
            ev.add("directional_derivative_checks", case=name, step=step, direction=direction,
                   scaled_error=error, native_scaled_error=native_error)
        else:
            fp, fm = ref.assemble(plus, alpha, True), ref.assemble(minus, alpha, True)
            if fp.branches == base.branches == fm.branches:
                fd_u = np.r_[(fp.ru-fm.ru)/ops.scale, (fp.ra-fm.ra)*ops.length**2]/denom
                ku = np.r_[tension_blocks(ops, base.kuu)[:, label],
                           base.kau[:, label]/ops.scale[label]*ops.length**2]
                ev.add("fixed_alpha_derivative_checks", case=name, column=label, step=step,
                       block="Kuu and Kau", status="SMOOTH", scaled_error=relative(fd_u, ku, FD_FLOOR))
            else:
                ev.add("fixed_alpha_derivative_checks", case=name, column=label, step=step,
                       block="Kuu and Kau", status="BRANCH_TRANSITION")
        if full_drill:
            kp, km = coefficient(ops, bp.tangent), coefficient(ops, bm.tangent)
            derivatives.append((drilling(ops, plus, kp)[0]-drilling(ops, minus, km)[0])/denom/ops.scale)
            frozen_derivatives.append(
                (drilling(ops, plus, k)[0]-drilling(ops, minus, k)[0])/denom/ops.scale)
            coefficient_gradient.append((kp-km)/denom)
    if full_drill and all_smooth:
        numerator = ops.drill.T * (ops.drill@u)
        gradient = np.asarray(coefficient_gradient).T
        omitted = (numerator @ gradient)/ops.scale[:, None]
        return np.asarray(derivatives).T, np.asarray(frozen_derivatives).T, omitted, gradient
    return None


def enhanced_fd(ev, name, ops, ref, u, alpha, blocks):
    for step in (STEPS[2], STEPS[3], STEPS[4]):
        for j, unit in enumerate(np.eye(5)):
            da = step * ops.length**2 * unit
            p, m = ref.assemble(u, alpha+da, True), ref.assemble(u, alpha-da, True)
            if p.branches != blocks.branches or m.branches != blocks.branches:
                ev.add("fixed_alpha_derivative_checks", case=name, column=j, step=step,
                       block="Kua and H", status="BRANCH_TRANSITION")
                continue
            den = 2*step
            fd = np.r_[(p.ru-m.ru)/ops.scale, (p.ra-m.ra)*ops.length**2]/den
            analytic = np.r_[blocks.kua[:, j]/ops.scale, blocks.haa[:, j]*ops.length**2]*ops.length**2
            ev.add("fixed_alpha_derivative_checks", case=name, column=j, step=step,
                   block="Kua and H", status="SMOOTH", scaled_error=relative(fd, analytic, FD_FLOOR))


def evaluate_element(ev, geom, case, full=True):
    xy = nodes(geom)
    ops = Operators(xy)
    key = f"{geom}/{case}"
    prefix, u = targets(ops, case)
    native = NativeElement(xy, 0.)
    ref = Reference(ops)
    for i, subtarget in enumerate(prefix, 1):
        _, _, state, _, synced = update_observation(native, subtarget, ops, ev, key, f"prefix_{i}")
        if not synced:
            raise RuntimeError(f"Native replay did not synchronize at {key}/prefix_{i}")
        commit_comparison(native, ref, ops.strain(subtarget, state["A0"]), ev, key, f"prefix_{i}")

    K, rhs, state, updates, synced = update_observation(native, u, ops, ev, key, "trial")
    initial = state["A1"]
    alpha, base, hist = ref.solve(u, initial)
    newton_row(ev, key, ops, alpha, base, hist, "native_sections")
    if case in {"E02", "P03", "P05", "P06", "U01"} and geom == "square":
        alt, alt_base, alt_history = ref.solve(u, initial + ops.length**2 *
                                               np.array([.0002, -.0001, .0003, -.0002, .00015]))
        newton_row(ev, key, ops, alt, alt_base, alt_history, "alternate_guess")
        for route in ("native", "constrained"):
            oracle = Reference(ops, route=route)
            past = np.zeros(5)
            for subtarget in prefix:
                past, sub, _ = oracle.solve(subtarget, past)
                oracle.commit_strains(sub.strain)
            oa, ob, oh = oracle.solve(u, past)
            newton_row(ev, key, ops, oa, ob, oh, route)
            ev.add("independent_section_integration", case=key, route=route,
                   branch_match=ob.branches == base.branches,
                   max_strain_error=N.absmax(ob.strain-base.strain),
                   max_resultant_error=N.absmax(ob.stress-base.stress),
                   max_section_tangent_error=max(N.relative(N.scaled(c), N.scaled(r))
                                                 for c, r in zip(ob.tangent, base.tangent, strict=True)),
                   scaled_schur_error=relative(tension_blocks(ops, ob.schur()),
                                               tension_blocks(ops, base.schur()), FD_FLOOR))

    conditioning(ev, key, ops, u, alpha, base, initial)
    observed = ref.assemble(u, state["A0"], True)
    comparison = compare_at_state(ops, state, observed, u, K, rhs)
    ev.add("uncondensed_residual_comparison", case=key, native_ru=comparison.pop("ru"),
           native_ra=comparison.pop("ra"), reference_ru=observed.ru, reference_ra=observed.ra,
           **{k: v for k, v in comparison.items() if not k.endswith("uu_error") and
              k not in ("kau_error", "kua_error", "haa_error")})
    ev.add("uncondensed_tangent_blocks", case=key, **{k: comparison[k] for k in
           ("kuu_error", "kua_error", "kau_error", "haa_error")})
    strain_error = N.absmax(ops.G@(alpha-state["A0"]))
    ev.add("enhanced_equilibrium_native", case=key, mode="verification_synchronization",
           status="PASS" if synced and strain_error <= 5e-12 else "FAIL",
           native_alpha=state["A0"], reference_alpha=alpha, last_committed_alpha=initial,
           max_enhanced_strain_difference=strain_error, native_residual=norm(state["res"]),
           reference_residual=norm(base.ra), native_updates=updates, branches=base.branches)

    scaled_schur = tension_blocks(ops, base.schur())
    native_schur_error = relative(tension_blocks(ops, K), scaled_schur, FD_FLOOR)
    ev.add("schur_complement_comparison", case=key, native_vs_reference=native_schur_error,
           native_vs_arbitrary_state=relative(tension_blocks(ops, K),
                                              tension_blocks(ops, observed.schur()), FD_FLOOR),
           native_symmetric=relative(K.T, K, FD_FLOOR), branch_state=base.branches)
    nullspace(ops, xy, K, ev, key, "drilling_disabled")
    nullspace(ops, xy, K+drilling(ops, u, coefficient(ops, base.tangent))[1],
              ev, key, "frozen_default_drilling")
    dirs = [(i, v) for i, v in enumerate(np.eye(24))]
    dirs += [(name, d/norm(d)) for name, d in
             (("mixed_a", np.sin(np.arange(24)+1)), ("mixed_b", np.cos(2*np.arange(24)+1)))]
    start = len(ev.tables["condensed_fd_columns"])
    fingerprint_before = ref.history_fingerprint()
    for step in STEPS if full else STEPS[1:4]:
        first_difference(ev, key, ops, ref, u, alpha, base, K, step, dirs, False)
    enhanced_fd(ev, key, ops, ref, u, alpha, base)
    fingerprint_after = ref.history_fingerprint()
    unchanged = fingerprint_before == fingerprint_after
    ev.add("fixed_history_integrity", case=key, before_sha256=fingerprint_before,
           after_sha256=fingerprint_after, status="PASS" if unchanged else "FAIL")
    if not unchanged:
        raise RuntimeError(f"Committed section history changed during perturbations: {key}")
    rows = ev.tables["condensed_fd_columns"][start:]
    classical, native_classical = {}, {}
    for column, _ in dirs:
        eligible = [r for r in rows if r["column"] == column and "scaled_error" in r]
        if eligible:
            classical[column] = min(r["scaled_error"] for r in eligible)
            native_classical[column] = min(r["native_scaled_error"] for r in eligible)
    ref_pass = len(classical) == len(dirs) and max(classical.values()) <= RELATIVE
    native_pass = (synced and native_schur_error <= RELATIVE and len(native_classical) == len(dirs)
                   and max(native_classical.values()) <= RELATIVE)
    ev.add("condensed_tangent_comparison", case=key, columns_with_smooth_step=len(classical),
           required=len(dirs), reference_status="PASS" if ref_pass else "FAIL",
           native_status="PASS" if native_pass else "FAIL",
           max_reference_best_error=max(classical.values(), default=None),
           max_native_best_error=max(native_classical.values(), default=None),
           native_schur_error=native_schur_error)
    if geom != "square":
        ev.add("distorted_element_checks", geometry=geom, case=key, jacobian_min=min(ops.weights),
               jacobian_ratio=max(ops.weights)/min(ops.weights), area=sum(ops.weights),
               native_schur_error=native_schur_error, reference_pass=ref_pass, native_pass=native_pass,
               enhanced_residual=norm(state["res"]),
               max_enhanced_strain_difference=strain_error,
               drill_tangent_norm=norm(tension_blocks(ops, drilling(ops, u, coefficient(ops, base.tangent))[1])))
    commit_comparison(native, ref, observed.strain, ev, key, "synchronized_accept", alpha)
    print(f"{key}: equilibrium {synced}, reduced derivatives {ref_pass}/{native_pass}", flush=True)
    return dict(reference=ref_pass, native=native_pass, synchronized=synced)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--case", help="Run only a square fixture for diagnosis")
    args = parser.parse_args()
    ev = Evidence()
    results = {}
    try:
        inputs = {}
        if args.case:
            geometry_check(Operators(nodes("square")), nodes("square"), ev, "square")
            results[args.case] = evaluate_element(ev, "square", args.case)
        else:
            for geom in GEOMETRIES:
                xy = nodes(geom)
                ops = Operators(xy)
                inputs[geom] = {"coordinates_mm": xy.tolist(), "characteristic_length_mm": ops.length,
                                "targets": {}}
                geometry_check(ops, xy, ev, geom)
                for case in CASES if geom == "square" else ("E03", "P05"):
                    prefix, target = targets(ops, case)
                    inputs[geom]["targets"][case] = {"prefix": [u.tolist() for u in prefix],
                                                     "trial": target.tolist()}
                    results[f"{geom}/{case}"] = evaluate_element(ev, geom, case, full=geom=="square")
            write(args.out / "reproduction_inputs.json", {
                "dof_order": ["ux_mm", "uy_mm", "uz_mm", "rx_rad", "ry_rad", "rz_rad"],
                "per_node_order": [1, 2, 3, 4], "geometries": inputs,
                "drilling_stabilization_factor": 0.0, "fd_steps": STEPS,
                "seed": None,
            })
    finally:
        ev.flush(args.out)
        write(args.out / "element_campaign_summary.json", results)


if __name__ == "__main__":
    main()
