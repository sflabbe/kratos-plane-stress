"""Native paired element, derivative, energy and spectrum checks."""

import argparse
import json
from pathlib import Path

import numpy as np

from scripts.task07bb import native as N
from scripts.task07bb.portable import write
from scripts.task07bc1.campaign import Evidence
from scripts.task07bc1.drilling import rotation_amplitude, reference
from scripts.task07bc1.fixtures import GEOMETRIES, nodes, targets
from scripts.task07bc1.native_element import KM, NativeElement, trace
from scripts.task07bc1.operators import GAUSS, Operators, nodal_target, shape
from scripts.task07bc1.reference import FD_FLOOR, RELATIVE, STEPS, Reference, force_scale, norm, relative
from scripts.task07bc1a.replicas import independent_reference, mode
from scripts.task07bc1b.acceptance import variables
from scripts.task07bc1b.campaign import codes, fingerprint
from scripts.task07bc1b.native import LocalElement
from scripts.task07bc1c.oracle import (
    DRILL_FLOOR, FACTORS, NORMAL, PHYSICAL, coefficient_variants, coefficients,
    moment_force, relaxation, response, scaled, work_check,
)

D_CONTROLS = (("D01", "E03", .004), ("D02", "P05", 0.), ("D03", "P01", .004),
              ("D04", "P03", .004), ("D05", "P06", .004))
MATERIAL = (N.E, N.NU, N.THICKNESS)


def element(xy, factor, prefix=(), material=MATERIAL, stock=False, legacy=False):
    factory = NativeElement if stock else LocalElement
    native = factory(xy, factor, initialize=False, legacy=legacy)
    if stock and legacy:
        native.props.GetSubProperties(2).SetValue(KM.CONSTITUTIVE_LAW,
            KM.KratosGlobals.GetConstitutiveLaw(N.THREE_COMPONENT_INNER).Clone())
    young, poisson, thickness = material
    layer = native.props.GetSubProperties(2)
    layer.SetValue(KM.YOUNG_MODULUS, young)
    layer.SetValue(KM.POISSON_RATIO, poisson)
    native.props.SetValue(KM.THICKNESS, thickness)
    if not stock:
        native.props.SetValue(variables()[0], N.FY * thickness)
    trace.initialize(native.element, native.info)
    for u in prefix:
        native.begin()
        native.set_target(u)
        native.system()
        native.authorize()
        native.finalize()
    native.begin()
    return native


def sample(native, u):
    native.set_target(u)
    matrix, rhs = native.system()
    return matrix, -rhs, native.trial()


def observe_rows(ev, case, ops, native, native_k, k, factor):
    frame, weights = native.surface_geometry()
    np.testing.assert_allclose(frame, ops.frame, rtol=0., atol=3e-15)
    np.testing.assert_allclose(weights, ops.weights, rtol=3e-14)
    # Independent shape functions plus directly observed native reference frame.
    # The rr and rp blocks then identify the weighted coefficients and signed
    # physical parts of each native row separately from the geometry oracle.
    native_frame = np.kron(np.eye(8), frame)
    lhs = native_frame @ native_k @ native_frame.T
    rows = np.array([shape(*pt)[0] for pt in GAUSS])
    inv = np.linalg.inv(rows)
    recovered = inv.T @ lhs[np.ix_(NORMAL, NORMAL)] @ inv
    np.testing.assert_allclose(recovered, np.diag(k), atol=1e-8, rtol=1e-12)
    physical = np.linalg.solve(-rows.T * recovered.diagonal(), lhs[np.ix_(NORMAL, PHYSICAL)])
    observed = np.empty((4, 24))
    observed[:, NORMAL], observed[:, PHYSICAL] = -rows, physical
    observed = observed @ native_frame
    assert norm((observed - ops.drill) / ops.scale) <= 1e-12
    for i, (actual, expected) in enumerate(zip(observed, ops.drill, strict=True), 1):
        ev.add("drilling_row_checks", case=case, factor=factor, point=i,
               native_block_reconstruction=actual, independent_geometry_row=expected,
               native_weight_mm2=weights[i-1], independent_weight_mm2=ops.weights[i-1],
               max_scaled_row_error=N.absmax((actual-expected)/ops.scale))
    return recovered.diagonal()


def virgin(ev):
    materials = (("square", MATERIAL, 0.1), ("rectangle", (74000., .21, .75), .01),
                 ("distorted", (185000., .38, 4.), .2),
                 ("parallelogram", (98000., -.15, 1.25), .005))
    for geometry, material, factor in materials:
        xy = nodes(geometry)
        ops = Operators(xy)
        u = 0.2 * targets(ops, "E03")[1] + rotation_amplitude(ops, .004)
        identity = []
        for stock in (True, False):
            models = []
            for f in (0., factor):
                print(f"Virgin coefficient: {geometry}, stock={stock}, factor={f:g}", flush=True)
                models.append(element(xy, f, material=material, stock=stock))
            systems = []
            for native in models:
                native.set_target(u)
                systems.append(native.system())
            lhs = systems[1][0] - systems[0][0]
            actual_force = systems[0][1] - systems[1][1]
            _, expected_force, expected_k = response(ops, u, factor, *material)
            assert relative(scaled(ops, lhs), scaled(ops, expected_k), DRILL_FLOOR) <= 1e-10
            assert relative(actual_force/ops.scale, expected_force/ops.scale, 1e-8) <= 1e-10
            k, unsimplified, virgin_native = coefficient_variants(ops, factor, *material)
            np.testing.assert_allclose(k, unsimplified, rtol=2e-14)
            np.testing.assert_allclose(k, virgin_native, rtol=2e-14)
            identity.append(observe_rows(ev, f"{geometry}/{'A' if stock else 'C'}/virgin",
                                         ops, models[1], lhs, k, factor))
        for i, values in enumerate(zip(k, unsimplified, virgin_native, *identity, strict=True), 1):
            ev.add("reference_coefficient_checks", geometry=geometry, point=i, young_MPa=material[0],
                   poisson=material[1], thickness_mm=material[2], factor=factor,
                   simplified_Nmm=values[0], unsimplified_Nmm=values[1], native_section_Nmm=values[2],
                   stock_pair_Nmm=values[3], candidate_pair_Nmm=values[4], status="PASS")


def derivatives(ev, key, native, ref, ops, u, tangent, branches, factor, directions=None):
    normal = ops.rotation[NORMAL]
    analytic = scaled(ops, tangent)
    steps = STEPS if directions is None else STEPS[1:4]
    full = directions is None
    if full:
        directions = list(enumerate(np.eye(24)))
        for label, direction in (("mixed_a", np.sin(np.arange(24)+1)),
                                 ("mixed_b", np.cos(2*np.arange(24)+1))):
            directions.append((label, direction/norm(direction)))
    accepted_steps = {}
    by_step = {step: {} for step in steps}
    for label, direction in directions:
        best = []
        for step in steps:
            pair = []
            for sign in (-1, 1):
                native.set_target(u + sign*step*direction/ops.scale)
                rhs = native.rhs()
                trial = native.trial()
                assert trial["status"][3] <= 1.
                pair.append((rhs, codes(ref, trial["strains"]), trial["status"][0]))
            lo, hi = pair
            smooth = lo[1] == branches == hi[1]
            row = dict(case=key, factor=factor, direction=label, perturbation_mm=step,
                       enhanced_residual_minus=lo[2], enhanced_residual_plus=hi[2],
                       branch_status="SMOOTH" if smooth else "BRANCH_TRANSITION")
            ev.add("tangent_branch_coverage", **row, base_branches=branches,
                   lower_branches=lo[1], upper_branches=hi[1])
            if smooth:
                fd = (lo[0]-hi[0])/(2*step*ops.scale)
                expected = analytic @ direction
                complete = relative(fd, expected, FD_FLOOR)
                # Normalize by the complete drilling row operator for columns
                # with zero directional normal force as well as nonzero ones.
                drilling = norm(normal @ (fd-expected))/max(norm(normal @ analytic), DRILL_FLOOR)
                row.update(complete_relative_error=complete, normal_rows_relative_error=drilling,
                           finite_difference=fd, analytical=expected)
                best.append((max(complete, drilling), complete, drilling, step, fd))
                by_step[step][label] = fd
            ev.add("condensed_fd_columns", **row)
        if best:
            accepted_steps[label] = min(best, key=lambda row: row[0])
    assert len(accepted_steps) == len(directions), (key, set(dict(directions))-set(accepted_steps))
    max_complete = max(row[1] for row in accepted_steps.values())
    max_drill = max(row[2] for row in accepted_steps.values())
    matrix_error = normal_error = None
    if full:
        fd = np.column_stack([accepted_steps[i][4] for i in range(24)])
        matrix_error = relative(fd, analytic, FD_FLOOR)
        normal_error = relative(normal @ fd, normal @ analytic, DRILL_FLOOR)
        assert max(matrix_error, normal_error) <= RELATIVE, (key, matrix_error, normal_error)
        for step, columns in by_step.items():
            if all(i in columns for i in range(24)):
                fd = np.column_stack([columns[i] for i in range(24)])
                ev.add("complete_tangent_comparison", case=key, factor=factor, perturbation_mm=step,
                       comparison="same_step_matrix", smooth_columns=24,
                       matrix_relative_error=relative(fd, analytic, FD_FLOOR),
                       normal_rows_relative_error=relative(normal @ fd, normal @ analytic, DRILL_FLOOR))
    assert max(max_complete, max_drill) <= RELATIVE, (key, max_complete, max_drill)
    ev.add("complete_tangent_comparison", case=key, factor=factor, comparison="best_smooth",
           smooth_columns=len(accepted_steps), matrix_relative_error=matrix_error,
           normal_rows_relative_error=normal_error, max_complete_direction_error=max_complete,
           max_normal_direction_error=max_drill, status="PASS")
    native.set_target(u)
    return max_complete, max_drill


def diagnostic_modes(ev, geometry, xy, ops, u, factor, physical, stiffness):
    scaled_kd = scaled(ops, stiffness)
    full = scaled(ops, physical + stiffness)
    eig = np.linalg.eigvalsh(scaled_kd)
    cutoff = max(1e-12, 1e-10 * max(eig))
    positive = eig[eig > cutoff]
    full_eig = np.linalg.eigvalsh((full + full.T)/2)
    free_spectrum = np.linalg.svd(full, compute_uv=False)
    full_rank = int(np.count_nonzero(free_spectrum > 1e-10 * free_spectrum[0]))
    if factor:
        relaxed, reduced, krr, coupling = relaxation(ops, stiffness, u)
        normal_eig = np.linalg.eigvalsh(krr)
        assert len(positive) == 4 and min(eig) >= -cutoff and min(normal_eig) > 0.
        assert norm(reduced) <= 1e-12 * norm(scaled_kd)
        assert norm(ops.drill @ relaxed) <= 1e-13
        local = ops.rotation @ u
        local[NORMAL] = 0.
        fixed = ops.rotation.T @ local
        fixed_energy = response(ops, fixed, factor)[0]
        relaxed_energy = response(ops, relaxed, factor)[0]
        n = -ops.drill @ ops.rotation.T[:, NORMAL]
        np.testing.assert_allclose(np.linalg.svd(n, compute_uv=False), [1., 1/np.sqrt(3), 1/np.sqrt(3), 1/3])
        ev.add("rotation_relaxation_checks", geometry=geometry, factor=factor, shape_det=np.linalg.det(n),
               stationary_nodal_target=relaxed, max_q=N.absmax(ops.drill @ relaxed),
               reduced_stiffness_norm_N_per_mm=norm(reduced), fixed_rz_energy_Nmm=fixed_energy,
               relaxed_rz_energy_Nmm=relaxed_energy, normal_condition=np.linalg.cond(krr))
    else:
        coupling, normal_eig = 0., np.zeros(4)
    rigid = []
    for i, axis in enumerate(np.eye(3)):
        dr = np.column_stack((np.cross(axis, xy-xy.mean(axis=0)), np.tile(axis, (4, 1)))).ravel()
        for name, target in ((f"translation_{i}", np.tile(np.r_[axis, np.zeros(3)], 4)),
                             (f"rotation_{i}", dr)):
            energy, force, _ = response(ops, target, factor)
            q = ops.drill @ target
            assert N.absmax(q) <= 2e-14
            rigid.append(ops.scale * target)
            ev.add("rigid_body_mode_checks", geometry=geometry, factor=factor, mode=name, q=q,
                   artificial_energy_Nmm=energy, **moment_force(force))
    restricted = np.linalg.qr(np.asarray(rigid).T, mode="complete")[0][:, 6:]
    reduced_full = restricted.T @ full @ restricted
    if factor == 0.:
        # Six kinematic modes and four unused normal rotations leave 14
        # physical directions with this unconstrained planar shell.
        augmented = np.column_stack((np.asarray(rigid).T, ops.rotation.T[:, NORMAL]))
        physical_rank = np.linalg.matrix_rank(augmented)
        physical_basis = np.linalg.qr(augmented, mode="complete")[0][:, physical_rank:]
        reduced_full = physical_basis.T @ full @ physical_basis
    ev.add("drilling_spectrum", geometry=geometry, factor=factor, rank=len(positive),
           nullity=24-len(positive), positive_N_per_mm=positive, normal_N_per_mm=normal_eig,
           min_eigenvalue_N_per_mm=min(eig), physical_normal_coupling_N_per_mm=coupling,
           free_complete_rank=full_rank, complete_nullity=24-full_rank,
           complete_numerical_rigid_rank=6,
           rigid_action_scaled_norm=norm(full @ np.asarray(rigid).T),
           complete_signed_spectrum_N_per_mm=full_eig, restricted_condition=np.linalg.cond(reduced_full))
    return min(positive, default=0.), np.linalg.cond(reduced_full)


def check_modes(ev, key, ops, factor, physical, uncondensed, kd):
    for kind in ("membrane_normal", "membrane_shear", "membrane_nonaffine", "bending", "transverse_shear"):
        canonical = mode(ops, kind) if kind != "transverse_shear" else nodal_target(ops, sx=1.)
        canonical = canonical / norm(canonical*ops.scale)
        fixed = ops.rotation @ canonical
        fixed[NORMAL] = 0.
        fixed = ops.rotation.T @ fixed
        for label, target in (("compatible", canonical), ("fixed_normal", fixed)):
            energy, force, _ = response(ops, 0.01 * target, factor)
            q = ops.drill @ target
            phys = float(target @ physical @ target)
            fixed_alpha = float(target @ uncondensed @ target)
            artificial = float(target @ kd @ target)
            resolved = abs(phys) > 1e-10 * norm(scaled(ops, physical))
            if label == "compatible":
                assert N.absmax(q) <= 1e-14
            ev.add("compatible_mode_checks", case=key, mode=kind, factor=factor, boundary=label,
                   q_per_mm=q, amplitude_mm=0.01, energy_Nmm=energy, **moment_force(force))
            ev.add("physical_mode_stiffness_checks", case=key, mode=kind, factor=factor, boundary=label,
                   physical_N_per_mm=phys, artificial_N_per_mm=artificial,
                   physical_relative_shift=abs(artificial/phys) if resolved else None,
                   physical_at_fixed_alpha_N_per_mm=fixed_alpha,
                   fixed_alpha_relative_shift=abs(artificial/fixed_alpha)
                   if abs(fixed_alpha) > 1e-10 * norm(scaled(ops, uncondensed)) else None,
                   classification="RESOLVED" if resolved else "MECHANISM", enhanced="equilibrated")


def controls(ev, inputs, sweep=False):
    if sweep:
        cases = [(geometry, name, name, .004) for geometry in GEOMETRIES for name in ("E03", "P05")]
        cases += [(geometry, "P06", "P06", .004) for geometry in ("square", "distorted")]
    else:
        cases = [("square", label, name, amplitude) for label, name, amplitude in D_CONTROLS]
        cases += [("square", name, name, .004) for name in ("E01", "E02", "P02", "P04", "U01", "reversal")]
        cases += [(geometry, "D04", "P03", .004) for geometry in GEOMETRIES if geometry != "square"]
        cases += [("square", "D06_below", "D06_below", .003), ("square", "D06_above", "D06_above", .003)]
    for geometry, label, name, amplitude in cases:
        xy = nodes(geometry)
        ops = Operators(xy)
        if name == "reversal":
            _, p05 = targets(ops, "P05")
            prefix, pure = [p05], -0.75*p05
        elif name.startswith("D06"):
            activation = N.FY / (N.E/(1-N.NU**2)*np.sqrt(1-N.NU+N.NU**2))
            multiplier = 1-1e-6 if name.endswith("below") else 1+1e-6
            prefix, pure = [], nodal_target(ops, ex=activation*multiplier)
        else:
            prefix, pure = targets(ops, name)
        u = pure + rotation_amplitude(ops, amplitude)
        key = f"{geometry}/{label}"
        inputs[key] = dict(nodes=xy.tolist(), prefix=[v.tolist() for v in prefix], target=u.tolist(),
                           drilling_amplitude=amplitude, factors=list(FACTORS if sweep else (0., 0.1)))
        ref, accepted = reference(ops, prefix)
        alpha, block, _ = ref.solve(u, accepted)
        expected = block.schur()
        if not sweep and not name.startswith("D06"):
            independent, independent_alpha = independent_reference(ops, prefix)
            _, alt, _ = independent.solve(u, independent_alpha)
            assert relative(scaled(ops, alt.schur()), scaled(ops, expected), FD_FLOOR) <= RELATIVE
            assert norm((alt.ru-block.ru)/ops.scale) <= 1e-9 * force_scale(ops)
            assert alt.branches == block.branches
            block, expected = alt, alt.schur()
        zero = element(xy, 0., prefix)
        k0, r0, t0 = sample(zero, u)
        for factor in (FACTORS if sweep else (.1,)):
            native = zero if factor == 0. else element(xy, factor, prefix)
            before = fingerprint(native)
            k, r, trial = sample(native, u)
            energy, force, stiffness = response(ops, u, factor)
            actual_kd, actual_rd = k-k0, r-r0
            drill_error = relative(scaled(ops, actual_kd), scaled(ops, stiffness), DRILL_FLOOR)
            force_error = norm((actual_rd-force)/ops.scale)
            total_error = relative(scaled(ops, k), scaled(ops, expected+stiffness), FD_FLOOR)
            total_force = norm((r-block.ru-force)/ops.scale)
            np.testing.assert_array_equal(k, native.lhs())
            np.testing.assert_array_equal(r, -native.rhs())
            assert drill_error <= 1e-9 and force_error <= 2e-10
            assert total_error <= RELATIVE and total_force <= 1e-9*force_scale(ops)
            for field in ("alpha", "strains", "stresses", "status", "newton", "globalization"):
                np.testing.assert_array_equal(trial[field], t0[field], err_msg=f"{key}/{field}")
            for actual, baseline in zip(native.layer_output(), zero.layer_output(), strict=True):
                np.testing.assert_array_equal(actual, baseline, err_msg=f"{key}/committed_layers")
            for variable in (N.LAYER_ALPHA, N.LAYER_DISSIPATION):
                np.testing.assert_array_equal(native.section_output(variable), zero.section_output(variable),
                                              err_msg=f"{key}/committed_history")
            check = ref.assemble(u, trial["alpha"], True)
            assert check.branches == block.branches
            ev.add("eas_independence_checks", case=key, factor=factor, alpha=trial["alpha"],
                   enhanced_residual=trial["status"][0], independent_r_alpha=check.ra, independent_H=check.haa,
                   scaled_H_singular_values=trial["status"][14:19], history_sha256=before,
                   branch_codes=check.branches, native_trial_equal=True, committed_layers_equal=True,
                   native_section_evaluations=trial["status"][5])
            ev.add("drilling_force_comparison", case=key, factor=factor, native=actual_rd, independent=force,
                   scaled_absolute_error_N=force_error, complete_scaled_force_error_N=total_force, **moment_force(force))
            ev.add("drilling_tangent_comparison", case=key, factor=factor, native=actual_kd, independent=stiffness,
                   scaled_relative_error=drill_error, complete_vs_reference_relative_error=total_error)
            if factor > 0 and not sweep:
                observe_rows(ev, key, ops, native, actual_kd, coefficients(ops, factor), factor)
            if name.startswith("D06"):
                delta = 2e-6 * u
                pair = [sample(native, u + sign*delta)[2] for sign in (-1, 1)]
                branches = [codes(ref, point["strains"]) for point in pair]
                assert branches[0] != branches[1]
                ev.add("tangent_branch_coverage", case=key, factor=factor, direction="archived_transition_bracket",
                       branch_status="BRANCH_TRANSITION_DIAGNOSTIC", base_branches=check.branches,
                       lower_branches=branches[0], upper_branches=branches[1])
                derivative = (None, None)
            else:
                direction = np.sin(np.arange(24)+1)
                derivative = derivatives(ev, key, native, ref, ops, u, k, check.branches, factor,
                                         [("mixed_sweep", direction/norm(direction))] if sweep else None)
            assert fingerprint(native) == before
            if sweep:
                min_eig, condition = diagnostic_modes(ev, key, xy, ops, u, factor, k0, stiffness)
                check_modes(ev, key, ops, factor, expected, block.kuu, stiffness)
                _, radial_work, _ = work_check(ops, np.zeros(24), u, factor)
                ev.add("factor_sensitivity", case=key, factor=factor, energy_Nmm=energy,
                       work_Nmm=radial_work, min_positive_eigenvalue_N_per_mm=min_eig,
                       restricted_condition=condition, enhanced_residual=trial["status"][0],
                       active_layers=sum(s.count("P") for s in check.branches),
                       layer_strain_equal=True, native_max_direction_error=derivative[0],
                       native_normal_direction_error=derivative[1], **moment_force(force))
            print(f"{key} factor={factor:g}: candidate tangent {total_error:.3g}, FD {derivative}", flush=True)


def energy_campaign(ev):
    for geometry in ("square", "distorted"):
        ops = Operators(nodes(geometry))
        _, p05 = targets(ops, "P05")
        _, p06 = targets(ops, "P06")
        dr = rotation_amplitude(ops, .004)
        zero = np.zeros(24)
        path = (zero, .3*(p05+dr), p05+dr, p06-0.8*dr, .5*(p06-.8*dr), zero)
        factor = .1
        previous, total = zero, 0.
        for i, u in enumerate(path):
            energy, force, kd = response(ops, u, factor)
            quadratic = .5 * float(u @ kd @ u)
            direction = np.cos(np.arange(24)+1) / ops.scale
            delta = 1e-5 * direction
            samples = [response(ops, u+sign*delta, factor)[:2] for sign in (-1, 1)]
            de = (samples[1][0]-samples[0][0])/2e-5
            df = (samples[1][1]-samples[0][1])/2e-5
            assert abs(energy-quadratic) <= 1e-11
            assert abs(de-force @ direction) <= 1e-8
            assert relative(df/ops.scale, (kd @ direction)/ops.scale, DRILL_FLOOR) <= 1e-9
            ev.add("drilling_energy_checks", geometry=geometry, step=i, factor=factor, target=u,
                   energy_Nmm=energy, matrix_energy_Nmm=quadratic, gradient_fd_N=de,
                   force_dot_direction_N=force @ direction, derivative_error=norm((df-kd @ direction)/ops.scale))
            energy_b, work, error = work_check(ops, previous, u, factor)
            total += work
            ev.add("drilling_incremental_work_checks", geometry=geometry, step=i, factor=factor,
                   artificial_energy_Nmm=energy_b, increment_Nmm=work, accumulated_signed_Nmm=total,
                   exact_identity_error_Nmm=error)
            previous = u
        assert abs(total) <= 1e-11
        u = p05 + dr
        expected = response(ops, u, factor)[1]
        for label, prefix in (("virgin", []), ("nonproportional", [p06]), ("reverse", [-p05])):
            positive = element(nodes(geometry), factor, prefix)
            zero_model = element(nodes(geometry), 0., prefix)
            actual = sample(positive, u)[1] - sample(zero_model, u)[1]
            error = norm((actual-expected)/ops.scale)
            assert error <= 2e-10
            ev.add("drilling_energy_checks", geometry=geometry, factor=factor, target=u,
                   history=label, committed_history_sha256=fingerprint(positive),
                   energy_Nmm=response(ops, u, factor)[0], native_force_error_N=error)


def native_negative_controls(ev):
    archive = Path("results/mitc4_consistency_audit/replica_inputs.json")
    archived = json.loads(archive.read_text())["drilling"]
    for geometry, case in (("square", "P06"), ("distorted", "P06"), ("square", "E03")):
        xy = nodes(geometry)
        ops = Operators(xy)
        fixture = archived[f"{geometry}/{case}"]
        prefix, u = np.asarray(fixture["prefix"]), np.asarray(fixture["u"])
        zero, positive = (element(xy, factor, prefix) for factor in (0., .1))
        _, pure = targets(ops, case)
        for boundary, target in (("imposed_rotation", u), ("compatible", pure),
                                 ("free_stationary", ops.zero_drill(u))):
            k0, r0, _ = sample(zero, target)
            k, r, _ = sample(positive, target)
            energy = .5 * float(target @ (r-r0))
            oracle_energy = response(ops, target, .1)[0]
            assert abs(energy - oracle_energy) <= 1e-10
            work_scale = abs(float(pure @ r0))
            direction = mode(ops, "membrane_shear", True)
            kd = float(direction @ (k-k0) @ direction)
            physical = float(direction @ k0 @ direction)
            ev.add("native_negative_controls", geometry=geometry, fixture=case, boundary=boundary,
                   factor=.1, artificial_work_Nmm=energy, historical_physical_work_scale_Nmm=work_scale,
                   artificial_work_ratio=energy/work_scale, fixed_rz_shear_shift=kd/physical)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--group", choices=("all", "virgin", "derivative", "sweep", "energy"), default="all")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    ev, inputs = Evidence(), {}
    try:
        if args.group in ("all", "virgin"):
            virgin(ev)
        if args.group in ("all", "derivative"):
            controls(ev, inputs.setdefault("derivative", {}))
        if args.group in ("all", "sweep"):
            controls(ev, inputs.setdefault("factor_sweep", {}), sweep=True)
        if args.group in ("all", "energy"):
            energy_campaign(ev)
            native_negative_controls(ev)
    finally:
        ev.flush(args.out)
        write(args.out / "element_inputs.json", inputs)


if __name__ == "__main__":
    main()
