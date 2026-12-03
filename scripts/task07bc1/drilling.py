"""Pair native default and disabled drilling and differentiate fixed-history forces."""

import argparse
from pathlib import Path

import numpy as np

from scripts.task07bb import native as N
from scripts.task07bb.portable import write
from scripts.task07bc1.campaign import Evidence, first_difference, tension_blocks, update_observation
from scripts.task07bc1.fixtures import nodes, targets
from scripts.task07bc1.native_element import NativeElement
from scripts.task07bc1.operators import Operators, nodal_target
from scripts.task07bc1.reference import (
    DRILL_FACTOR, EQUILIBRIUM, RELATIVE, Reference, coefficient, drilling, enhanced_scale,
    force_scale, norm, relative,
)

DRILL_FLOOR = 0.42
STEPS = (2e-7, 6e-8, 2e-8)
NORMAL_SHAPE = np.array([1., -.4, .75, .2])


def rotation_amplitude(ops, amplitude):
    return ops.rotation.T[:, 5::6] @ (amplitude * NORMAL_SHAPE)


def replay(xy, ops, prefix, factor, legacy=False):
    native = NativeElement(xy, factor, legacy)
    for subtarget in prefix:
        _, _, _, _, synced = update_observation(native, subtarget, ops, Evidence(),
                                                 "", "native_prefix")
        if not synced:
            raise RuntimeError("Could not synchronize native prefix")
        native.finalize()
    return native


def native_pair(xy, ops, prefix, u, legacy=False):
    systems = []
    for factor in (0., None):
        native = replay(xy, ops, prefix, factor, legacy)
        K, rhs, state, _, synced = update_observation(native, u, ops, Evidence(), "", "pair")
        if not synced:
            raise RuntimeError("Native drilling pair did not reach enhanced equilibrium")
        systems.append((K, -rhs, state["A0"]))
    (K0, f0, a0), (K1, f1, a1) = systems
    return K1-K0, f1-f0, K1, norm(a1-a0)


def reference(ops, prefix):
    ref = Reference(ops)
    previous = np.zeros(5)
    for subtarget in prefix:
        previous, accepted, _ = ref.solve(subtarget, previous)
        ref.commit_strains(accepted.strain)
    return ref, previous


def native_difference(xy, ops, prefix, u, plus_minus, step, legacy=False):
    columns = []
    delta = step * ops.length
    for direction in plus_minus:
        du = delta*direction/ops.scale
        _, fp, _, _ = native_pair(xy, ops, prefix, u+du, legacy)
        _, fm, _, _ = native_pair(xy, ops, prefix, u-du, legacy)
        columns.append((fp-fm)/(2*delta)/ops.scale)
    return np.asarray(columns).T


def compare_drill(ev, key, geom, case, amplitude, native_fd=False):
    xy = nodes(geom)
    ops = Operators(xy)
    prefix, base_u = targets(ops, case)
    u = base_u + rotation_amplitude(ops, amplitude)
    ref, initial = reference(ops, prefix)
    alpha, base, _ = ref.solve(u, initial)
    pure_base = ref.assemble(base_u, alpha)
    k = coefficient(ops, base.tangent)
    expected_r, frozen = drilling(ops, u, k)
    native_frozen, native_r, total, alpha_pair_error = native_pair(xy, ops, prefix, u)
    normal_rows = ops.rotation[5::6]
    ev.add("drilling_residual_comparison", case=key, scale_length_mm=ops.length, geometry=geom,
           amplitude_rad=amplitude, strain=ops.drill@u, coefficient_N_mm=k,
           physical_strain_change=N.absmax(base.strain-pure_base.strain),
           residual_reference=expected_r, residual_native=native_r,
           scaled_force_error=norm((native_r-expected_r)/ops.scale)/force_scale(ops),
           maximum_force_error=N.absmax((native_r-expected_r).reshape(4, 6)[:, :3]),
           maximum_moment_error=N.absmax((native_r-expected_r).reshape(4, 6)[:, 3:]),
           alpha_pair_difference=alpha_pair_error)
    # Independent least-squares recovery from the native paired LHS, for each
    # distinct integration-point drilling map. It also checks the area factors.
    station_matrices = np.array([np.outer(d, d).ravel() for d in ops.drill]).T
    k_recovered = np.linalg.lstsq(station_matrices, native_frozen.ravel(), rcond=None)[0]
    dirs = list(enumerate(np.eye(24)))
    for step in STEPS:
        value = first_difference(ev, key, ops, ref, u, alpha, base, total-native_frozen,
                                 step, dirs, True)
        if value is None:
            ev.add("drilling_full_derivative_checks", case=key, step=step,
                   status="BRANCH_OR_EQUILIBRIUM_EXCLUDED")
            continue
        recomputed, numerical_frozen, omitted, gradient = value
        frozen_scaled = tension_blocks(ops, frozen)
        native_scaled = tension_blocks(ops, native_frozen)
        complete_scaled = tension_blocks(ops, total)
        ev.add("drilling_frozen_coefficient_checks", case=key, step=step, coefficients=k,
               recovered_native_coefficients=k_recovered,
               native_error=relative(native_scaled, frozen_scaled, DRILL_FLOOR),
               fixed_coefficient_fd_error=relative(numerical_frozen, frozen_scaled, DRILL_FLOOR),
               residual_from_native_coefficients_error=norm(
                   (drilling(ops, u, k_recovered)[0]-native_r)/ops.scale))
        missing = recomputed-native_scaled
        normal_frozen = normal_rows @ frozen_scaled
        normal_error = normal_rows @ missing
        dimensional = missing*np.outer(ops.scale, ops.scale)
        moment = (normal_rows @ dimensional)
        ev.add("drilling_full_derivative_checks", case=key, step=step, status="SMOOTH",
               complete_relative_error=norm(missing)/norm(complete_scaled + missing),
               full_drill_relative_error=relative(native_scaled, recomputed, DRILL_FLOOR),
               normal_rotation_rows_error=norm(normal_error)/max(norm(normal_frozen), DRILL_FLOOR),
               pure_normal_rotation_block_error=norm(normal_error@normal_rows.T)/max(
                   norm(normal_frozen@normal_rows.T), DRILL_FLOOR),
               native_lhs_asymmetry=relative(complete_scaled, complete_scaled.T, DRILL_FLOOR),
               full_residual_asymmetry=relative(complete_scaled+missing,
                                               (complete_scaled+missing).T, DRILL_FLOOR),
               max_translation_force_per_mm=N.absmax(dimensional.reshape(4, 6, 4, 6)[:, :3, :, :3]),
               max_normal_moment_per_mm=N.absmax(moment.reshape(4, 4, 6)[:, :, :3]),
               recomputed_norm=norm(recomputed), frozen_norm=norm(frozen_scaled))
        ev.add("drilling_missing_term_comparison", case=key, step=step, amplitude_rad=amplitude,
               max_coefficient=max(k), coefficient_derivative_norm=norm(gradient),
               coefficient_derivative=gradient,
               scaled_missing_norm=norm(missing), scaled_predicted_omission=norm(omitted),
               unexplained_norm=norm(missing-omitted),
               unexplained_relative=norm(missing-omitted)/max(norm(recomputed), DRILL_FLOOR),
               predicted_matrix=omitted, native_minus_full=-missing)
        if native_fd and step == STEPS[1]:
            physical = native_difference(xy, ops, prefix, u, np.eye(24), step)
            ev.add("drilling_native_fd", case=key, step=step,
                   native_vs_reference_error=relative(physical, recomputed, DRILL_FLOOR),
                   full_native_missing_term=norm(physical-native_scaled),
                   absolute_unexplained_norm=norm(physical-native_scaled-omitted))
            mixed = np.sin(np.arange(24)+1)
            mixed /= norm(mixed)
            du = step*ops.length*mixed/ops.scale
            bp, bm = ref.assemble(u+du, alpha, True), ref.assemble(u-du, alpha, True)
            if bp.branches == base.branches == bm.branches:
                kp, km = coefficient(ops, bp.tangent), coefficient(ops, bm.tangent)
                dp = drilling(ops, u+du, kp)[0]
                dm = drilling(ops, u-du, km)[0]
                fd = (dp-dm)/(2*step*ops.length)/ops.scale
                term = ops.drill.T @ ((ops.drill@u)*(kp-km)/(2*step*ops.length))
                ev.add("drilling_fixed_alpha_direction", case=key, step=step,
                       branch_state=base.branches, direction=mixed, fixed_alpha_fd=fd,
                       fixed_alpha_omission=term/ops.scale, equilibrated_fd=recomputed@mixed,
                       unexplained_norm=norm(fd-frozen_scaled@mixed-term/ops.scale))
    print(f"{key}: max k={max(k):.8g}, drilling strain={norm(ops.drill@u):.8g}", flush=True)


def yield_transition(ev):
    # Elastic uniaxial-strain trial q/Fy=1 at this target. The two sides use
    # independent virgin section histories and are reported as a transition.
    xy = nodes("square")
    ops = Operators(xy)
    ref = Reference(ops)
    activation = N.FY / (N.E/(1-N.NU**2)*np.sqrt(1-N.NU+N.NU**2))
    for factor in (1-1e-6, 1+1e-6):
        u = nodal_target(ops, ex=activation*factor) + rotation_amplitude(ops, .003)
        a, b, _ = ref.solve(u)
        k = coefficient(ops, b.tangent)
        _, native_r, _, _ = native_pair(xy, ops, [], u)
        ev.add("drilling_transition_diagnostics", case="D06", kind="constitutive activation",
               scale=factor, strain=activation*factor, k=k, alpha=a, branches=b.branches,
               native_moments=(ops.rotation@native_r)[5::6],
               enhanced_scaled_residual=norm(b.ra)/enhanced_scale(ops),
               status="DIAGNOSTIC", reason="No maximum or coefficient-selection index in source")


def legacy_check(ev):
    for geom in ("square", "distorted"):
        xy = nodes(geom)
        ops = Operators(xy)
        prefix, u = targets(ops, "P01")
        u += rotation_amplitude(ops, .004)
        Kd, _, total, _ = native_pair(xy, ops, prefix, u, legacy=True)
        for step in STEPS[1:]:
            measured = native_difference(xy, ops, prefix, u, np.eye(24), step, legacy=True)
            missing = measured-tension_blocks(ops, Kd)
            ev.add("legacy_drilling_comparison", geometry=geom, case="D03", step=step,
                   scaled_missing_norm=norm(missing),
                   complete_relative_error=norm(missing)/norm(tension_blocks(ops, total)+missing),
                   status="DIAGNOSTIC")
    print("Legacy three-component paired derivative evaluated", flush=True)


def conditioning_paths(ev):
    for name in ("square", "distorted", "slender"):
        ops = Operators(nodes(name))
        prefix, target = targets(ops, "P05")
        ref, alpha = reference(ops, prefix)
        for value in (0.25, 0.50, 0.65, 0.80, 1., 1.25, 1.55, 1.5, 1.4):
            alpha, data, hist = ref.solve(value*target, alpha)
            singular = np.linalg.svd(data.haa, compute_uv=False)
            ev.add("enhanced_loading_path", geometry=name, load_multiplier=value,
                   sigma_min=singular[-1], condition=singular[0]/singular[-1],
                   plastic_before_commit=sum(s.count("P") for s in data.branches),
                   alpha=alpha, iterations=len(hist)-1, residual=norm(data.ra))
            ref.commit_strains(data.strain)

    # For q = Fy and syy = sxx/2 the membrane plastic flow is pure exx.
    # Hence an EAS mode that produces only exx can approach zero stiffness.
    # This targeted diagnostic deliberately does not call native condensation.
    ops = Operators(nodes("square"))
    ref = Reference(ops)
    ey_singular = (0.5-N.NU)*N.FY/(N.E*np.sqrt(.75))
    for offset in (1e-4, 1e-5, 1e-6, 1e-8, 0.):
        u = nodal_target(ops, ex=.003, ey=ey_singular+offset)
        b = ref.assemble(u, np.zeros(5), True)
        singular = np.linalg.svd(b.haa, compute_uv=False)
        ev.add("enhanced_near_singularity", offset=offset, ey=ey_singular+offset,
               sigma_min=singular[-1], singular_values=singular,
               eigenvalues=np.linalg.eigvalsh((b.haa+b.haa.T)/2),
               rank=int(np.count_nonzero(singular > 1e-10*singular[0])),
               residual=norm(b.ra), branches=b.branches,
               passes_enhanced_residual=norm(b.ra)/enhanced_scale(ops) <= EQUILIBRIUM,
               status="DIAGNOSTIC_NO_NATIVE_SOLVE")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--case", choices=("D01", "D02", "D03", "D04", "D05", "D06"))
    args = parser.parse_args()
    ev = Evidence()
    try:
        for key, case, value in (("D01", "E03", .004), ("D02", "P05", 0.),
                                 ("D03", "P01", .004), ("D04", "P03", .004),
                                 ("D05", "P06", .004)):
            if args.case is None or args.case == key:
                compare_drill(ev, key, "square", case, value, native_fd=key != "D02")
        if args.case is None:
            for amp in (.0002, .001, .002, .008, .016):
                compare_drill(ev, f"D04_a{amp:g}", "square", "P03", amp)
            for geom in ("rectangle", "parallelogram", "skew", "trapezoid", "distorted", "slender"):
                compare_drill(ev, f"D04_{geom}", geom, "P03", .004, native_fd=geom=="distorted")
            conditioning_paths(ev)
            legacy_check(ev)
        if args.case is None or args.case == "D06":
            yield_transition(ev)
    finally:
        # The drilling campaign uses the same derivative machinery for branch
        # checks. Keep its extra rows separate from the primary stage archives.
        for name in ("condensed_fd_columns", "fixed_alpha_derivative_checks", "tangent_branch_coverage"):
            if name in ev.tables:
                ev.tables[f"drilling_{name}"] = ev.tables.pop(name)
        ev.flush(args.out)
    rows = ev.tables["drilling_missing_term_comparison"]
    remaining = max((r["unexplained_relative"] for r in rows), default=None)
    write(args.out / "drilling_campaign_summary.json", {
        "status": "DIAGNOSTIC" if args.case == "D06" else
                  ("PASS" if remaining is not None and remaining <= RELATIVE else "FAIL"),
        "smooth_rows": len(rows),
        "worst_remaining_scaled_relative": remaining,
        "selection_rule": "No max. One area-weighted linear combination per integration point.",
        "physical_fd_rows": len(ev.tables["drilling_native_fd"]),
    })


if __name__ == "__main__":
    main()
