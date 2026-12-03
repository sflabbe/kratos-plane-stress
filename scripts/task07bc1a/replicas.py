"""Controlled EAS callback, drilling and rank experiments on the C1 operators."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np

from scripts.task07bb import native as section
from scripts.task07bb.portable import write
from scripts.task07bc1.campaign import Evidence, tension_blocks
from scripts.task07bc1.drilling import rotation_amplitude, reference
from scripts.task07bc1.fixtures import nodes, targets
from scripts.task07bc1.operators import Operators, nodal_target
from scripts.task07bc1.reference import (
    EQUILIBRIUM, FD_FLOOR, Reference, coefficient, drilling, enhanced_scale, norm, relative,
)

EAS_CASES = (
    ("virgin", "E01", "virgin"), ("prescribed_before_assembly", "E03", "mixed"),
    ("prescribed_only", "E03", "prescribed"), ("mixed_fixed_free", "E03", "mixed"),
    ("repeat_assembly", "P03", "repeat"), ("lhs_then_rhs", "P03", "lhs_rhs"),
    ("rhs_then_lhs", "P03", "rhs_lhs"), ("repeat_update_then_refresh", "P03", "repeat_update"),
    ("nonaffine", "E02", "mixed"), ("partial_membrane_plastic", "P01", "mixed"),
    ("mixed_membrane_shear_plastic", "P03", "mixed"),
    ("nonproportional", "P06", "history"), ("unloading", "U01", "history"),
)
DRILL_CASES = ("E03", "P02", "P03", "P05", "P06", "U01")
RANK_OFFSETS = (1e-4, 1e-5, 1e-6, 1e-8, 0.)
RANK_TOL = 1e-10
ACCURACY = 1e-7


def independent_reference(ops, prefix):
    ref = Reference(ops, route="constrained")
    alpha = np.zeros(5)
    for u in prefix:
        alpha, block, _ = ref.solve(u, alpha)
        ref.commit_strains(block.strain)
    return ref, alpha


def eas_cases(ev, inputs):
    for name, fixture, schedule in EAS_CASES:
        ops = Operators(nodes("square"))
        prefix, trial = targets(ops, fixture)
        # A nonaffine affine-dominant membrane state with both elastic and active points.
        if name == "partial_membrane_plastic":
            trial = nodal_target(ops, ex=.0009, ey=-.0002, nonaffine=.0015)
        ref, accepted_alpha = independent_reference(ops, prefix)
        accepted = prefix[-1] if prefix else np.zeros(24)
        base = trial.copy()
        if schedule in ("mixed", "history", "lhs_rhs", "rhs_lhs", "repeat_update"):
            base[14] = accepted[14]
        elif schedule == "virgin":
            base[:] = accepted
        callback = accepted.copy()
        update_base = base.copy()
        if schedule == "repeat_update":
            update_base = trial.copy()
            base = trial.copy()
        inputs[name] = dict(fixture=fixture, schedule=schedule, accepted_u=accepted.tolist(),
                            accepted_alpha=accepted_alpha.tolist(), assembly_u=base.tolist(),
                            target_u=trial.tolist(), prefix=[u.tolist() for u in prefix])
        initial = ref.assemble(base, accepted_alpha)
        if schedule in ("repeat", "lhs_rhs", "rhs_lhs", "repeat_update"):
            replay = ref.assemble(base, accepted_alpha)
            if not np.array_equal(initial.ra, replay.ra):
                raise RuntimeError(f"Fixed-history reassembly changed residual for {name}")
        if schedule == "repeat_update":
            # Linear OpenSees update-only clears the just-consumed cache. A
            # separate force/tangent evaluation is needed to repopulate it.
            callback = trial.copy()
        equilibrium, exact, iterations = ref.solve(trial, accepted_alpha)
        for route, basepoint, block, use_ra, has_cache in (
            ("pinned_kratos", callback, initial, True, True),
            ("assembly_reference", base, initial, True, True),
            ("accepted_reference_control", accepted, initial, True, True),
            ("opensees_update_then_rhs", update_base, initial, True, True),
            ("opensees_linear_rhs_then_lhs", update_base, initial, False, True),
            ("opensees_stale_update_base_control", callback, initial, True, True),
            ("opensees_update_without_reassembly", update_base, initial, False, False),
        ):
            delta_u = trial - basepoint
            rhs = block.kau @ delta_u + (block.ra if use_ra else 0.)
            correction = -np.linalg.solve(block.haa, rhs) if has_cache else np.zeros(5)
            alpha = accepted_alpha + correction
            measured = ref.assemble(trial, alpha, True)
            ev.add("eas_update_replica_checks", case=name, fixture=fixture, schedule=schedule, route=route,
                   cache_state="available" if has_cache else "cleared",
                   cached_residual_used=use_ra, assembly_u=base, increment_base_u=basepoint,
                   increment_u=delta_u, accepted_alpha=accepted_alpha, correction=correction, alpha=alpha,
                   equilibrium_alpha=equilibrium, local_iterations=len(iterations)-1,
                   residual_before=norm(initial.ra), residual_after=norm(measured.ra),
                   scaled_residual_after=norm(measured.ra)/enhanced_scale(ops),
                   residual_equilibrated=norm(exact.ra), branch_flags=";".join(measured.branches),
                   equilibrium_section_strain=exact.strain,
                   section_strain_max_error=np.max(np.abs(measured.strain-exact.strain)),
                   scaled_condensed_force_error=norm((measured.condensed_force()-exact.ru)/ops.scale),
                   relative_condensed_tangent_error=relative(tension_blocks(ops, measured.schur()),
                                                              tension_blocks(ops, exact.schur()), FD_FLOOR))
        print(f"EAS {name}: local equilibrium after {len(iterations)-1} corrections", flush=True)


def peer_schedule(ev, inputs):
    """Linear peer cache ownership with old section trials after a direct nodal write."""
    ops = Operators(nodes("square"))
    ref, alpha0 = independent_reference(ops, [])
    origin = np.zeros(24)
    _, prescribed = targets(ops, "E03")
    _, plastic = targets(ops, "P03")
    inputs["peer_trial_targets"] = {"elastic": prescribed.tolist(), "plastic": plastic.tolist()}

    def update(u, last_u, alpha, cache, rhs_available):
        if cache is None:
            return alpha.copy()
        residual = cache.ra if rhs_available else np.zeros(5)
        return alpha - np.linalg.solve(cache.haa, residual+cache.kau@(u-last_u))

    initial = ref.assemble(origin, alpha0)
    a_elastic = update(prescribed, origin, alpha0, initial, False)
    a_plastic = update(plastic, origin, alpha0, initial, True)
    plastic_trial = ref.assemble(plastic, a_plastic)
    for label, u, last_u, alpha, cache, has_rhs in (
        ("initial_rhs_lhs_then_prescribed_update", prescribed, origin, alpha0, initial, False),
        ("initial_rhs_lhs_then_plastic_update", plastic, origin, alpha0, initial, False),
        ("plastic_update_same_u_no_assembly", plastic, plastic, a_plastic, None, False),
        ("plastic_update_same_u_rhs_then_lhs", plastic, plastic, a_plastic, plastic_trial, False),
        ("plastic_update_same_u_lhs_then_rhs", plastic, plastic, a_plastic, plastic_trial, True),
        ("reverted_elastic_u_with_rejected_rhs_cache", prescribed, prescribed, a_elastic, plastic_trial, True),
        ("reverted_elastic_u_cache_cleared_control", prescribed, prescribed, a_elastic, None, False),
    ):
        before = ref.assemble(u, alpha)
        after = update(u, last_u, alpha, cache, has_rhs)
        actual = ref.assemble(u, after)
        ev.add("opensees_cache_schedule_checks", scenario=label, nodal_increment=norm(u-last_u),
               cached_residual=norm(cache.ra) if has_rhs else 0., enhanced_before=norm(before.ra),
               enhanced_after=norm(actual.ra), alpha_change=norm(after-alpha))


def mode(ops, kind, normal_rotations_fixed=False):
    if kind == "membrane_normal":
        u = nodal_target(ops, ex=1.)
    elif kind == "membrane_shear":
        u = nodal_target(ops, xy=1.)
    elif kind == "membrane_nonaffine":
        u = nodal_target(ops, nonaffine=1.)
    else:
        u = nodal_target(ops, kx=1. / ops.length)
    if normal_rotations_fixed:
        local = ops.rotation @ u
        local[5::6] = 0.
        u = ops.rotation.T @ local
    return u / norm(u * ops.scale)


def drill_cases(ev, inputs):
    _, thickness_weights, _, layer_operators = section.layer_map(section.POINTS)
    C0 = np.einsum("l,lia,ij,ljb->ab", thickness_weights, layer_operators,
                   section.elastic_matrix(), layer_operators)
    for geometry in ("square", "distorted"):
        xy = nodes(geometry)
        ops = Operators(xy)
        rigid = []
        for axis in np.eye(3):
            translation = np.tile(np.r_[axis, np.zeros(3)], 4)
            rotation = np.column_stack((np.cross(axis, xy-xy.mean(axis=0)), np.tile(axis, (4, 1)))).ravel()
            rigid.extend((translation, rotation))
        k0 = coefficient(ops, np.broadcast_to(C0, (4, 8, 8)))
        virgin = Reference(ops).assemble(np.zeros(24), np.zeros(5))
        if not np.allclose(k0, coefficient(ops, virgin.tangent), rtol=2e-14, atol=0.):
            raise RuntimeError("Reference drilling must recover the virgin native coefficient")
        for fixture in DRILL_CASES:
            prefix, pure = targets(ops, fixture)
            ref, initial = reference(ops, prefix)
            u = pure + rotation_amplitude(ops, .004)
            inputs[f"{geometry}/{fixture}"] = dict(prefix=[v.tolist() for v in prefix], u=u.tolist())
            alpha, base, _ = ref.solve(u, initial)
            k = coefficient(ops, base.tangent)
            q = ops.drill @ u
            kc = tension_blocks(ops, base.schur())
            normal = ops.rotation[5::6]
            h = 6e-8 * ops.length
            physical_cols, coefficient_cols, force_cols = [], [], []
            derivatives = {candidate: [] for candidate in ("zero", "reference", "recomputed", "frozen")}
            for idx, direction in enumerate(np.eye(24)):
                for step in (h, h/3, h/10):
                    delta = step * direction / ops.scale
                    _, plus, _ = ref.solve(u+delta, alpha)
                    _, minus, _ = ref.solve(u-delta, alpha)
                    if plus.branches == base.branches == minus.branches:
                        break
                else:
                    continue
                physical_cols.append(idx)
                kp, km = coefficient(ops, plus.tangent), coefficient(ops, minus.tangent)
                coefficient_cols.append((kp-km)/(2*step))
                force_cols.append((plus.ru-minus.ru)/(2*step)/ops.scale)
                for candidate, pair in (
                    ("zero", (np.zeros(4), np.zeros(4))), ("reference", (k0, k0)),
                    ("recomputed", (kp, km)), ("frozen", (k, k)),
                ):
                    derivative = drilling(ops, u+delta, pair[0])[0] - drilling(ops, u-delta, pair[1])[0]
                    derivatives[candidate].append(derivative/(2*step)/ops.scale)
            indices = np.array(physical_cols, dtype=int)
            full = len(indices) == 24
            physical_fd = np.asarray(force_cols).T
            missing = (ops.drill.T @ (q[:, None]*np.asarray(coefficient_cols).T))/ops.scale[:, None]
            for candidate, selected, differentiated, rule in (
                ("zero", np.zeros(4), False, "zero"),
                ("reference_elastic_C1", k0, False, "reference"),
                ("stock_recomputed_frozen_lhs", k, False, "recomputed"),
                ("held_current_C2", k, False, "frozen"),
                ("differentiated_current_C3", k, True, "recomputed"),
            ):
                force, stiffness = drilling(ops, u, selected)
                kd = tension_blocks(ops, stiffness)
                tangent = (kc + kd)[:, indices]
                if differentiated:
                    tangent = tangent + missing
                fd = physical_fd + np.asarray(derivatives[rule]).T
                normal_eigenvalues = np.linalg.eigvalsh(normal @ kd @ normal.T)
                ev.add("drilling_candidate_comparison", geometry=geometry, fixture=fixture, candidate=candidate,
                       active_layers=sum(flags.count("P") for flags in base.branches),
                       coefficients_Nmm=selected, smooth_columns=len(indices),
                       status="ALL_COLUMNS" if full else "BRANCH_LIMITED",
                       relative_fd_error=relative(tangent, fd, FD_FLOOR),
                       max_column_fd_error=max(relative(a, b, FD_FLOOR) for a, b in zip(tangent.T, fd.T)),
                       relative_asymmetry=relative(tangent, tangent.T, FD_FLOOR) if full else None,
                       normal_rotation_eigenvalues_N_per_mm=normal_eigenvalues,
                       max_force_N=np.max(np.abs(force.reshape(4, 6)[:, :3])),
                       max_moment_Nmm=np.max(np.abs(force.reshape(4, 6)[:, 3:])),
                       **{f"{kind}_change": float(v @ stiffness @ v)/max(abs(v @ base.schur() @ v), FD_FLOOR)
                          for kind in ("membrane_normal", "membrane_shear", "membrane_nonaffine", "bending")
                          for v in (mode(ops, kind),)},
                       **{f"{kind}_fixed_rz_change": float(v @ stiffness @ v)/max(abs(v @ base.schur() @ v), FD_FLOOR)
                          for kind in ("membrane_normal", "membrane_shear", "membrane_nonaffine", "bending")
                          for v in (mode(ops, kind, True),)},
                       max_rigid_tangent_scaled=norm(kd @ (np.array(rigid)*ops.scale).T))
                # Integrate drilling work along the same fixed-history, radial
                # normal-rotation path. Its integral is exact since only q varies.
                energy = float(.5*q @ (selected*q))
                physical_work_scale = abs(float(pure @ base.ru))
                ev.add("drilling_energy_checks", geometry=geometry, fixture=fixture, candidate=candidate,
                       energy_Nmm=energy if rule in ("zero", "reference", "frozen") else None,
                       fixed_physical_state_rotation_work_Nmm=energy,
                       physical_generalized_work_scale_Nmm=physical_work_scale,
                       rotation_work_ratio=energy / max(physical_work_scale, 1e-12),
                       held_to_reference_refresh_work_Nmm=float(.5*q @ ((k0-k)*q)),
                       zero_drill_compatible_force=norm(drilling(ops, pure, selected)[0]))
            print(f"Drilling {geometry}/{fixture}: {len(indices)}/24 smooth columns", flush=True)


def rank_row(ev, name, block, ops, elastic, *, range_space=False):
    H0 = elastic.haa
    scale = 1./np.sqrt(np.diag(H0))
    Hs = scale[:, None]*block.haa*scale
    U, s, Vh = np.linalg.svd(Hs)
    rank = int(np.count_nonzero(s > RANK_TOL*s[0]))
    rhs = scale[:, None]*np.column_stack((block.ra, block.kau/ops.scale))
    kappa = s[0]/s[-1] if s[-1] else np.inf
    numerical_budget = 5*np.finfo(float).eps*kappa
    inverse_defect = eta = None
    if rank == 5:
        x = np.linalg.solve(Hs, rhs)
        residual = np.linalg.norm(Hs @ x-rhs, axis=0)
        denom = s[0]*np.linalg.norm(x, axis=0)+np.linalg.norm(rhs, axis=0)
        eta = float(np.max(np.divide(residual, denom, out=np.zeros_like(residual), where=denom != 0)))
        inverse_defect = norm(Hs @ np.linalg.solve(Hs, np.eye(5))-np.eye(5))
    sv = np.linalg.svd(block.haa, compute_uv=False)
    ev.add("enhanced_rank_diagnostics", fixture=name, sigma_min=sv[-1], sigma_max=sv[0],
           scaled_singular_values=s, rank=rank, scaled_condition=kappa,
           roundoff_budget=numerical_budget, backward_error=eta, inverse_defect=inverse_defect,
           enhanced_residual=norm(block.ra), enhanced_scale=enhanced_scale(ops),
           policy="ELIGIBLE" if rank == 5 and numerical_budget <= ACCURACY else "REJECT")
    if range_space:
        v = scale*Vh[-1]
        v = v/norm(v)
        q = ops.G @ v
        # Clip only roundoff-negative eigenvalues in the diagnostic square root.
        terms = []
        min_eigen = []
        for weight, C, strain in zip(ops.weights, block.tangent, q, strict=True):
            eig, vec = np.linalg.eigh((C+C.T)/2)
            min_eigen.append(eig[0])
            terms.append(weight*norm(np.sqrt(np.maximum(eig, 0.))*(vec.T @ strain))**2)
        ev.add("enhanced_range_space_checks", fixture=name, null_mode=v, mode_strain=q,
               direct_energy=float(v @ block.haa @ v), square_root_energy=sum(terms),
               point_energies=terms, minimum_section_eigenvalue=min(min_eigen),
               residual_null_projection=abs(v @ block.ra),
               coupling_null_projection=norm((v @ block.kau)/ops.scale),
               nodal_null_force=norm((block.kua @ v)/ops.scale),
               projected_residual_vector=U[:, rank:].T @ rhs[:, 0])


def rank_cases(ev, inputs):
    ops = Operators(nodes("square"))
    ref = Reference(ops)
    zero = np.zeros(5)
    elastic = ref.assemble(np.zeros(24), zero)
    center = (.5-section.NU)*section.FY/(section.E*np.sqrt(.75))
    inputs["rank_offsets"] = list(RANK_OFFSETS)
    inputs["rank_center_ey"] = center
    rank_row(ev, "elastic_square", elastic, ops, elastic)
    for offset in RANK_OFFSETS:
        target = nodal_target(ops, ex=.003, ey=center+offset)
        rank_row(ev, f"offset_{offset:g}", ref.assemble(target, zero), ops, elastic,
                 range_space=offset == 0.)
    independent, _ = independent_reference(ops, [])
    singular = independent.assemble(target, zero, True)
    rank_row(ev, "constrained_3D_singular", singular, ops, elastic, range_space=True)
    _, _, vectors = np.linalg.svd(singular.haa)
    for gp, (point, strain, q) in enumerate(zip(independent.sections, singular.strain,
                                               ops.G @ vectors[-1], strict=True)):
        for layer, (law, history, retained, direction) in enumerate(zip(
                point.layers, point.history, point.B @ strain, point.B @ q, strict=True)):
            solution = law.solve(retained, history, tangent=True)
            tangent = solution.schur
            ev.add("enhanced_null_layer_checks", gp=gp, layer=layer,
                   active=solution.history.alpha > history.alpha,
                   direction=direction, stress=solution.retained_stress,
                   scaled_null_leakage=norm(tangent @ direction)/max(norm(tangent)*norm(direction), 1e-30))
    for geometry, fixture in (("square", "P03"), ("square", "P05"), ("distorted", "P05"),
                              ("slender", "P05"), ("distorted", "E03")):
        ops = Operators(nodes(geometry))
        prefix, u = targets(ops, fixture)
        ref, start = reference(ops, prefix)
        _, block, _ = ref.solve(u, start)
        initial = Reference(ops).assemble(np.zeros(24), zero)
        rank_row(ev, f"{geometry}_{fixture}", block, ops, initial)
    for case, r, K in (("compatible", [2., 0.], [[1.], [0.]]),
                       ("incompatible_residual", [2., 1.], [[1.], [0.]]),
                       ("incompatible_coupling", [2., 0.], [[1.], [1.]])):
        H = np.diag([2., 0.])
        K = np.array(K)
        x = np.array([1., 0.])
        v = np.array([0., 1.])
        ev.add("enhanced_range_space_checks", fixture=case, null_mode=v,
               residual_null_projection=abs(v @ r), coupling_null_projection=norm(v @ K),
               nodal_null_force=norm(K.T @ v), residual_of_representative=norm(H @ x-r),
               force_change_between_representatives=norm(K.T @ (x+v)-K.T @ x))


def distorted_trajectory(ev, work):
    """Reconstruct finite observed S03 states from their fresh native callback logs."""
    for name in ("S03_coupled_bending_shear", "S03_subdivided"):
        ops = Operators(nodes("distorted"))
        ref = Reference(ops)
        with (work/name/"strategy_eas_callbacks.csv").open(newline="", encoding="utf-8") as file:
            callbacks = list(csv.DictReader(file))
        with (work/name/"solver_inputs.csv").open(newline="", encoding="utf-8") as file:
            target = next(csv.DictReader(file))
        u = np.asarray(json.loads(target["nodal_target"]))
        scale = np.array([1., 1., 1., section.THICKNESS, section.THICKNESS, section.THICKNESS, 1., 1.])
        elast = ref.assemble(np.zeros(24), np.zeros(5))

        def record(stage, data, displacement, iteration):
            H0 = np.sqrt(np.diag(elast.haa))
            s = np.linalg.svd(data.haa/np.outer(H0, H0), compute_uv=False)
            cs = np.linalg.svd(data.tangent/np.outer(scale, scale), compute_uv=False)
            ev.add("distorted_trajectory_checks", case=name, stage=stage, iteration=iteration,
                   max_scaled_strain=np.max(np.abs(data.strain*scale)),
                   scaled_nodal_norm=norm(displacement*ops.scale), enhanced_residual=norm(data.ra),
                   min_scaled_H_singular=s[-1], scaled_H_condition=s[0]/s[-1],
                   min_section_rank=min(np.count_nonzero(c>1e-10*c[0]) for c in cs))

        _, exact, _ = ref.solve(u)
        record("equilibrated_target", exact, u, 0)
        for cb in callbacks:
            for stage, nodal, alpha in (("assembly", "u_at_assembly", "callback_alpha_before"),
                                         ("post_update", "actual_updated_u", "callback_alpha_after")):
                disp = ops.rotation.T @ np.asarray(json.loads(cb[nodal]))
                try:
                    data = ref.assemble(disp, np.asarray(json.loads(cb[alpha])))
                except RuntimeError as err:
                    ev.add("distorted_trajectory_checks", case=name, stage=stage, iteration=cb["iteration"],
                           scaled_nodal_norm=norm(disp*ops.scale), reason=str(err).splitlines()[0])
                else:
                    record(stage, data, disp, cb["iteration"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--native", type=Path, required=True)
    args = parser.parse_args()
    ev = Evidence()
    inputs = {"eas": {}, "drilling": {}, "rank": {}, "drilling_amplitude_rad": .004}
    try:
        eas_cases(ev, inputs["eas"])
        peer_schedule(ev, inputs["eas"])
        drill_cases(ev, inputs["drilling"])
        rank_cases(ev, inputs["rank"])
        distorted_trajectory(ev, args.native)
    finally:
        ev.flush(args.out)
        write(args.out / "replica_inputs.json", inputs)


if __name__ == "__main__":
    main()
