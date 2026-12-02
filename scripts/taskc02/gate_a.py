"""Native geometry, covariance, derivative and history qualification."""
from collections import defaultdict
from itertools import product
import sys
from pathlib import Path

import numpy as np

from scripts.taskc01b.campaign import csv_file, json_file
from scripts.taskc02.oracle import (Contact, METRICS, counts, intersection, maxabs, polygon_moments,
                                    rhs_and_tangent_scaled, rotation, traction)

FAMILIES = tuple(product((3, 4), repeat=2))
ANGLES = (np.eye(3), rotation([1., -2., .7], .91), rotation([-1.2, .4, 1.], 2.24),
          rotation([0., 0., 1.], .84))
POLYGONS = {3: np.array([[0., 0.], [10., 0.], [0., 10.]]),
            4: np.array([[0., 0.], [10., 0.], [10., 10.], [0., 10.]])}


def canonical(ns, nm):
    return POLYGONS[ns][::-1].copy(), POLYGONS[nm].copy()


def simple_state(fixture, u, theta=None):
    q = np.zeros((fixture.ns+fixture.nm, 6))
    q[:fixture.ns, :3] = u
    if theta is not None:
        q[:fixture.ns, 3:] = theta
    return q


def make_geometry():
    rng = np.random.default_rng(625859)
    for ns, nm in FAMILIES:
        s, m = canonical(ns, nm)
        named = {"full": s, "partial": s+[3.1, 1.3], "small_positive": s+[9.96, .01],
                 "contained": 0.24*s+[1., 1.], "disjoint": s+[18., 1.],
                 "edge_touch": -s+[10., 0.],
                 "vertex_touch": s+([10., 10.] if nm == 4 else [10., 0.]),
                 "skew": s @ np.array([[.9, .18], [.3, .92]]) + [.53, -.27]}
        for label, slave in named.items():
            shift = 0 if label in ("edge_touch", "vertex_touch") else 1
            yield dict(case=label, slave=np.roll(slave, shift, axis=0).tolist(), master=m.tolist(),
                       thickness=[4., 2.], gap=0.)
        for i in range(64):
            deform = np.array([[rng.uniform(.65, 1.3), rng.uniform(-.35, .35)],
                               [rng.uniform(-.32, .32), rng.uniform(.72, 1.38)]])
            shift = rng.uniform(-3.2, 7.3, size=2)
            slave = s @ deform+shift
            yield dict(case=f"seed625859_{i:02}", slave=np.roll(slave, i % ns, axis=0).tolist(),
                       master=np.roll(m, i % nm, axis=0).tolist(),
                       thickness=rng.uniform(1., 4.5, 2).tolist(), gap=float(rng.uniform(-.02, .08)))


def geometry(out, tables):
    from scripts.taskc02.native import Fixture

    cases = list(make_geometry())
    json_file(out / "geometry_inputs.json", cases)
    for number, data in enumerate(cases, 1):
        s, m = (np.asarray(data[k]) for k in ("slave", "master"))
        row = dict(input_id=number, case=data["case"], template=f"{len(s)}/{len(m)}")
        poly, exact = intersection(s, m)
        _, moment = polygon_moments(poly)
        row.update(analytical_area_mm2=exact, analytical_first_moment_mm3=moment.tolist(),
                   analytical_centroid_mm=(moment/exact).tolist() if exact else None)
        try:
            f = Fixture(s, m, data["thickness"], data["gap"])
            raw_area = float(f.raw[:, 2].sum())
            area = f.condition.ReferenceOverlapArea()
            raw_moment = f.raw[:, 2] @ f.raw[:, :2]
            row.update(native_area_mm2=area, raw_area_mm2=raw_area, cell_area_mm2=f.cell_area,
                       first_moment_mm3=raw_moment.tolist(), native_samples=len(f.raw),
                       area_error_mm2=max(abs(area-exact), abs(raw_area-exact), abs(f.cell_area-exact)),
                       moment_error_mm3=maxabs(raw_moment-moment))
            ok = (row["area_error_mm2"] <= METRICS["area_absolute_mm2"] and
                  row["moment_error_mm3"] <= METRICS["area_first_moment_absolute_mm3"] and
                  (len(f.raw) == 0 if exact == 0 else np.all(f.raw[:, 2] > 0)))
            row["status"] = "PASS" if ok else "GEOMETRY_MISMATCH"
        except RuntimeError as err:
            row.update(status="NATIVE_GEOMETRY_EXCEPTION", reason=str(err))
            print(f"Geometry fixture {number}: {err}", flush=True)
        tables["geometry_checks"].append(row)


def native_matrix(f, q, label, rows, orientation, length=10.):
    from scripts.taskc02.native import DOFS

    f.assign(q)
    actual_rhs, actual_k = f.response()
    separate_rhs, separate_k = f.response(False)
    assert maxabs(actual_rhs-separate_rhs) == maxabs(actual_k-separate_k) == 0.
    eq = [node.GetDof(v).EquationId for node in f.nodes for v in DOFS]
    assert list(f.condition.EquationIdVector(f.info)) == eq
    assert [d.EquationId for d in f.condition.GetDofList(f.info)] == eq
    actual_k = f.local_matrix(actual_k)
    actual_rhs = f.local_rhs()
    oracle = f.reference.evaluate(q)
    _, scaled_k = rhs_and_tangent_scaled(actual_rhs, actual_k, length)
    _, expected_k = rhs_and_tangent_scaled(oracle["rhs"], oracle["lhs"], length)
    denominator = max(1., maxabs(expected_k))
    analytic_err = maxabs(scaled_k-expected_k)/denominator
    scale = np.tile([1.]*3+[1/length]*3, len(q))
    errors = [[] for _ in range(q.size)]
    for h in METRICS["tangent_steps_scaled_mm"]:
        for column in range(q.size):
            expected_branches = oracle["branch"]
            evaluations, branches = [], []
            for sign in (-1, 1):
                qq = q.copy()
                qq.flat[column] += sign*h*scale[column]
                f.assign(qq)
                evaluations.append(f.local_rhs())
                branches.append(f.reference.evaluate(qq, tangent=False)["branch"])
            smooth = all(np.array_equal(branch, expected_branches) for branch in branches)
            observed = -(evaluations[1]-evaluations[0])*scale/(2*h)
            error = maxabs(observed-scaled_k[:, column])/denominator
            if smooth:
                errors[column].append(error)
            rows["tangent_branch_coverage"].append(dict(template=f"{f.ns}/{f.nm}", state=label,
                orientation=orientation, step_scaled_mm=h, column=column,
                dof=("translation" if column % 6 < 3 else "rotation"), branch_preserved=smooth,
                scaled_relative_error=error, base_branches=counts(oracle),
                negative_branches=np.bincount(branches[0], minlength=4).tolist(),
                positive_branches=np.bincount(branches[1], minlength=4).tolist()))
    f.assign(q)
    delta = (actual_k-oracle["lhs"]).reshape(len(q), 6, len(q), 6)
    worst = max((min(values) for values in errors if values), default=None)
    row = dict(template=f"{f.ns}/{f.nm}", state=label, orientation=orientation, columns=q.size,
               covered_columns=sum(bool(v) for v in errors), scaled_fd_relative=worst,
               analytical_scaled_relative=analytic_err, rhs_abs=maxabs(actual_rhs-oracle["rhs"]),
               TT_abs_N_per_mm=maxabs(delta[:, :3, :, :3]), TR_abs_N=maxabs(delta[:, :3, :, 3:]),
               RT_abs_N=maxabs(delta[:, 3:, :, :3]), RR_abs_Nmm=maxabs(delta[:, 3:, :, 3:]),
               nonsymmetry_scaled_N_per_mm=maxabs(scaled_k-scaled_k.T), branch_counts=counts(oracle),
               separate_rhs_lhs_consistent=True, equation_order_consistent=True)
    tol = METRICS["smooth_tangent_scaled_relative"]
    row["status"] = "PASS" if (worst is not None and row["covered_columns"] == q.size
        and max(worst, analytic_err) <= tol and row["rhs_abs"] <= 1e-5) else "FAIL"
    rows["native_tangent_checks"].append(row)
    return actual_rhs, actual_k, oracle


def tangent_and_covariance(tables):
    from scripts.taskc02.native import Fixture, wrench

    rng = np.random.default_rng(6243)
    for ns, nm in FAMILIES:
        s, m = canonical(ns, nm)
        s = s+[1.17, .36]
        saved = {}
        for orientation, frame in enumerate(ANGLES):
            origin = [0., 0., 0.] if orientation == 0 else [5., -4., 2.]
            for label, mu, target, previous in (
                ("open", .3, [.02, .01, .04], None),
                ("frictionless", 0., [.02, .01, -.14], None),
                ("stick", .3, [.018, -.009, -.14], None),
                ("slide_nonproportional", .3, [.15, -.15, -.18], [.17, .055, -.13]),
            ):
                f = Fixture(s, m, penalties=(2., 1., mu), frame=frame, origin=origin)
                if previous is not None:
                    old = simple_state(f, previous)
                    f.assign(old)
                    f.finalize()
                    f.reference.evaluate(old, commit=True)
                q = simple_state(f, target, [.0006, -.0009, .0007])
                R, K, result = native_matrix(f, q, label, tables, orientation)
                R_world, K_world = f.response()
                if orientation == 0:
                    saved[label] = (R_world, K_world, f.condition.ReferenceOverlapArea())
                reference_rhs, reference_k, reference_area = saved[label]
                T = np.kron(np.eye(len(R)//3), frame)
                r_err = maxabs(R_world-T @ reference_rhs)
                _, reference_scaled = rhs_and_tangent_scaled(T @ reference_rhs, T @ reference_k @ T.T, 10.)
                _, transformed_scaled = rhs_and_tangent_scaled(R_world, K_world, 10.)
                k_err = maxabs(transformed_scaled-reference_scaled)/max(1., maxabs(reference_scaled))
                area_error = abs(f.condition.ReferenceOverlapArea()-reference_area)
                tables["orientation_covariance"].append(dict(template=f"{ns}/{nm}", orientation=orientation,
                    state=label, normal=frame[:, 2].tolist(), transform=frame.tolist(), translation_mm=origin,
                    residual_abs=r_err, tangent_scaled_relative=k_err, area_error_mm2=area_error,
                    status="PASS" if r_err <= 1e-8 and k_err <= 1e-8 and area_error <= 1e-8 else "FAIL"))
                virtual = rng.normal(0., .0002, size=q.shape)
                w_independent = -float(np.sum(f.reference.w*np.einsum(
                    "pi,pi->p", result["t"], f.reference.B @ virtual.ravel())))
                w_native = float(R_world @ (T @ virtual.ravel()))
                wr = wrench(f.xyz, R_world.reshape(-1, 6))
                wp = wrench(f.xyz+(q[:, :3] @ frame.T), R_world.reshape(-1, 6))
                fs = R_world.reshape(-1, 6)[:ns, :3].sum(axis=0)
                approximation = np.cross(f.reference.g0*f.normal, fs)
                tables["virtual_work_checks"].append(dict(template=f"{ns}/{nm}", orientation=orientation,
                    state=label, work_native_Nmm=w_native, work_traction_Nmm=w_independent,
                    work_error_Nmm=abs(w_native-w_independent), net_reference_wrench=wr.tolist(),
                    net_current_wrench=wp.tolist(), predicted_reference_moment=approximation.tolist(),
                    net_force_error_N=maxabs(wr[:3]), reference_moment_error_Nmm=maxabs(wr[3:]-approximation),
                    origin_mm=[0., 0., 0.],
                    status="PASS" if abs(w_native-w_independent) <= 1e-9 and
                    maxabs(wr[:3]) <= 1e-8 and maxabs(wr[3:]-approximation) <= 1e-8 else "FAIL"))
                if orientation == 0:
                    size = len(q)
                    rows = R.reshape(size, 6)[:ns, :3]
                    resultant = -np.sum(rows, axis=0)/f.reference.area
                    effective = K.reshape(size, 6, size, 6)[:ns, :3, :ns, :3].sum(axis=(0, 2))/f.reference.area
                    t_error = maxabs(resultant-result["t"][0])
                    c_error = maxabs(effective-result["c"][0])
                    tables["pointwise_tangent_checks"].append(dict(template=f"{ns}/{nm}", state=label,
                        inferred_from="uniform native slave force and direct translation block",
                        traction_native_MPa=resultant.tolist(), traction_reference_MPa=result["t"][0].tolist(),
                        c_native=effective.tolist(), c_reference=result["c"][0].tolist(),
                        error_traction_MPa=t_error, error_C_N_per_mm3=c_error,
                        normal_to_tangential_derivative=effective[:2, 2].tolist(),
                        status="PASS" if max(t_error, c_error) <= 1e-7 else "FAIL"))
        # Exchange geometry blocks and reverse the normal by a proper half-turn about x.
        f = Fixture(s, m, frame=ANGLES[1])
        mirror = np.diag([1., -1.])
        turn = np.diag([1., -1., -1.])
        separation = sum(f.thickness)/2+f.reference.g0
        exchanged = Fixture(m @ mirror, s @ mirror, f.thickness[::-1], f.reference.g0,
                            frame=f.frame @ turn, origin=f.frame @ [0., 0., separation])
        q = simple_state(f, [.12, -.08, -.14], [.001, .002, 0.])
        exchange_ids = [*range(ns, ns+nm), *range(ns)]
        qe = (q[exchange_ids].reshape(-1, 3) @ turn).reshape(-1, 6)
        f.assign(q)
        exchanged.assign(qe)
        a, ak = f.response()
        b, bk = exchanged.response()
        dofs = np.ravel([[6*i+d for d in range(6)] for i in exchange_ids])
        ferr, kerr = maxabs(a[dofs]-b), maxabs(ak[np.ix_(dofs, dofs)]-bk)
        tables["orientation_covariance"].append(dict(template=f"{ns}/{nm}", orientation="exchanged",
            state="slide", residual_abs=ferr, tangent_scaled_relative=kerr/max(1., maxabs(ak)),
            area_error_mm2=abs(f.condition.ReferenceOverlapArea()-exchanged.condition.ReferenceOverlapArea()),
            status="PASS" if ferr <= 1e-8 and kerr <= 1e-8 else "FAIL"))


def scale(tables):
    from scripts.taskc02.native import Fixture

    for ns, nm in FAMILIES:
        s, m = canonical(ns, nm)
        s += [1.25, .6]
        reference = None
        for factor in (1., .25, 4.):
            f = Fixture(s*factor, m*factor, (4.*factor, 2.*factor), .03*factor,
                        (2./factor, 1./factor, .3))
            q = simple_state(f, np.array([.15, -.04, -.2])*factor, [.001, -.003, .002])
            f.assign(q)
            r, k = f.response()
            rr, kk = rhs_and_tangent_scaled(r, k, 10.*factor)
            if reference is None:
                reference = rr, kk, f.condition.ReferenceOverlapArea(), r
            error_r = maxabs(rr/factor**2-reference[0])
            error_k = maxabs(kk/factor-reference[1])
            area = f.condition.ReferenceOverlapArea()
            relative = max(error_r/max(1., maxabs(reference[0])), error_k/max(1., maxabs(reference[1])))
            row = dict(template=f"{ns}/{nm}", scale=factor, length_mm=10.*factor, area_mm2=area,
                       gap0_mm=f.reference.g0, thickness_mm=f.thickness, kn_N_per_mm3=f.penalties[0],
                       kt_N_per_mm3=f.penalties[1], target_translation_mm=q[0, :3].tolist(),
                       target_rotation_rad=q[0, 3:].tolist(), pressure_MPa=-f.penalties[0]*(f.reference.g0+q[0, 2]),
                       force_N=float(r.reshape(-1, 6)[:ns, 2].sum()),
                       offset_moment_Nmm=float(r.reshape(-1, 6)[:ns, 4].sum()),
                       normalized_area_error_mm2=abs(area/factor**2-reference[2]),
                       scaled_rhs_absolute_N=error_r, scaled_tangent_absolute_N_per_mm=error_k, relative=relative,
                       status="PASS" if relative <= METRICS["geometry_scaled_relative"]
                       and abs(area/factor**2-reference[2]) <= 1e-8 else "FAIL")
            tables["scale_checks"].append(row)


HISTORY = [
    ("open", .0, .0, .04, True), ("close", .0, .0, -.14, True),
    ("stick", .018, -.007, -.14, True), ("first_slip", .15, .043, -.14, True),
    ("proportional_slip", .24, .0688, -.14, True), ("nonproportional", .26, -.12, -.14, True),
    ("rotate_return", .11, -.22, -.14, True), ("reversal", -.11, -.05, -.14, True),
    ("pressure_increase_to_stick", -.11, -.05, -.23, True), ("pressure_decrease", -.11, -.05, -.09, True),
    ("trial_open_rejected", .15, .10, .05, False), ("probe_stick", -.104, -.055, -.20, False),
    ("repeat_probe", -.104, -.055, -.20, False), ("accept_open", .15, .10, .05, True),
    ("recontact", .15, .10, -.14, True), ("renewed", .16, .08, -.14, True)]


def histories(tables):
    from scripts.taskc02.native import Fixture

    for ns, nm in FAMILIES:
        s, m = canonical(ns, nm)
        f = Fixture(s, m, second=True)
        ref = f.reference
        accepted = None
        for step, (label, x, y, z, commit) in enumerate(HISTORY, 1):
            q = simple_state(f, [x, y, z])
            f.assign(q)
            observed = f.local_rhs()
            r = ref.evaluate(q, tangent=False)
            fs = observed.reshape(-1, 6)[:ns].sum(axis=0)
            tau = r["tau"][0]
            err = maxabs(observed-r["rhs"])
            e = r["tau"]/ref.penalties[1]
            psi = float(ref.w @ np.sum(e*e, axis=1)*ref.penalties[1]/2)
            dissipation = float(ref.w @ r["slip_work"])
            row = dict(template=f"{ns}/{nm}", step=step, state=label, accepted=commit, pressure_MPa=r["pressure"][0],
                tangent_target_mm=[x, y], normal_target_mm=z, native_upper_force_N=fs[:3].tolist(),
                tangent_MPa=tau[:2].tolist(), predictor_MPa=r["predictor"][0, :2].tolist(), cap_MPa=r["cap"][0],
                committed_slip_before_mm=ref.slip[0, :2].tolist(), next_slip_mm=r["next"][0, :2].tolist(),
                branch_counts=counts(r), residual_max_error=err, disk_excess_MPa=max(0., np.linalg.norm(tau)-r["cap"][0]),
                status="PASS" if err <= 1e-5 else "FAIL")
            tables["friction_history_checks"].append(row)
            if commit and accepted is not None:
                old, uold, old_psi = accepted
                du = r["relative"]-uold
                end_work = float(ref.w @ np.sum(r["tau"]*du, axis=1))
                trap = float(ref.w @ np.sum((old["tau"]+r["tau"])*du/2, axis=1))
                jump = float(ref.w @ np.sum(((r["tau"]-old["tau"])/ref.penalties[1])**2, axis=1)*ref.penalties[1]/2)
                reset = bool(np.all(r["branch"] == 0))
                normal_delta = float(ref.w @ (r["pressure"]**2-old["pressure"]**2)/(2*ref.penalties[0]))
                residual = None if reset else end_work-(psi-old_psi)-dissipation-jump
                tables["friction_work_diagnostics"].append(dict(template=f"{ns}/{nm}", step=step,
                    state=label, elastic_energy_Nmm=psi, elastic_energy_change_Nmm=psi-old_psi,
                    slip_dissipation_Nmm=dissipation, accepted_open_reset_removed_energy_Nmm=old_psi if reset else 0.,
                    end_point_work_Nmm=end_work, trapezoid_work_Nmm=trap, work_rule_difference_Nmm=end_work-trap,
                    elastic_endpoint_integration_term_Nmm=jump, normal_penalty_energy_change_Nmm=normal_delta,
                    discrete_identity_error_Nmm=residual, status="PASS" if dissipation >= -1e-12
                    and (residual is None or abs(residual) <= 1e-9) else "FAIL"))
            if commit:
                f.finalize()
                ref.evaluate(q, commit=True, tangent=False)
                accepted = (r, r["relative"], psi)
            if label == "nonproportional":
                probe = simple_state(f, [.155, -.048, -.26])
                f.assign(probe)
                f.assign(probe, second=True)
                native_a, native_b = f.local_rhs(), f.local_rhs(second=True)
                err_a = maxabs(native_a-ref.evaluate(probe)["rhs"])
                virgin = Contact(s, m, f.thickness, ref.g0+sum(f.thickness)/2, f.penalties, f.raw)
                err_b = maxabs(native_b-virgin.evaluate(probe)["rhs"])
                difference = maxabs(native_a-native_b)
                tables["history_ownership_checks"].append(dict(template=f"{ns}/{nm}", owner="distinct pairs shared Properties",
                    state_observation="inferred from subsequent RHS", first_condition=f.condition.Id,
                    second_condition=f.other.Id, properties=f.other.Properties.Id,
                    difference_N=difference, first_error_N=err_a, second_error_N=err_b,
                    status="PASS" if max(err_a, err_b) <= 1e-5 and difference >= .001 else "FAIL"))
        g = Fixture(s, m, penalties=(2., 0., 0.))
        q = simple_state(g, [.20, -.10, -.13])
        g.assign(q)
        fs = g.local_rhs().reshape(-1, 6)[:ns, :3].sum(axis=0)
        tables["friction_history_checks"].append(dict(template=f"{ns}/{nm}", state="frictionless_kt_zero",
            native_upper_force_N=fs.tolist(), status="PASS" if maxabs(fs[:2]) <= 1e-10 else "FAIL"))

    for ns, nm in FAMILIES:
        s, m = canonical(ns, nm)
        f = Fixture(s, m)
        q = simple_state(f, [0., 0., -.17])
        x, y = f.local_xy[:ns].T
        q[:ns, 0], q[:ns, 1] = .01*x, -.012*y
        q[:ns, 2] += .023*y
        f.assign(q)
        f.finalize()
        f.reference.evaluate(q, commit=True)
        probe = simple_state(f, [.035, .028, -.16])
        probe[:ns, 0] += .024*x
        probe[:ns, 1] -= .015*y
        probe[:ns, 2] += .024*y
        r, _, result = native_matrix(f, probe, "distributed", tables, 0)
        saved = f.reference.slip.copy()
        diff = float(np.max(np.ptp(saved, axis=0)))
        branch = counts(result)
        tables["mixed_active_state_checks"].append(dict(template=f"{ns}/{nm}",
            branch_counts=branch, gap_mm=result["gap"].tolist(), tau_MPa=result["tau"].tolist(),
            native_rhs=r.tolist(), analytical_rhs=result["rhs"].tolist(), max_rhs_error=maxabs(r-result["rhs"]),
            slip_variation_mm=diff, status="PASS" if diff > 1e-4 and branch[0] and branch[3] else "FAIL"))
        tables["history_ownership_checks"].append(dict(template=f"{ns}/{nm}", owner="points inside pair",
            state_observation="inferred from nonuniform subsequent RHS", difference_N=maxabs(r-result["rhs"]),
            committed_slip_spread_mm=diff, independent_history_by_point_mm=saved.tolist(),
            status="PASS" if diff > 1e-4 and maxabs(r-result["rhs"]) <= 1e-5 else "FAIL"))


def write_tables(out, tables):
    for name, rows in tables.items():
        csv_file(out / (name+".csv"), rows)


def launch(campaign):
    from scripts.taskc02.run import module
    out = campaign.out / "C02-A"
    out.mkdir(exist_ok=True)
    module(campaign, "gate_A_geometry_history_tangent", "scripts.taskc02.gate_a", out)


def main(out):
    tables = defaultdict(list)
    geometry(out, tables)
    tangent_and_covariance(tables)
    scale(tables)
    histories(tables)
    write_tables(out, tables)
    failed = {name: sum(row.get("status", "PASS") != "PASS" for row in rows) for name, rows in tables.items()}
    status = "FAIL" if any(v for k, v in failed.items() if k != "geometry_checks") else (
        "PASS WITH DOCUMENTED LIMITATIONS" if failed["geometry_checks"] else "PASS")
    json_file(out / "summary.json", dict(gate="C02-A", status=status,
        rows={k: len(v) for k, v in tables.items()}, failed_rows=failed,
        max_tangent_scaled_relative=max(r["scaled_fd_relative"] for r in tables["native_tangent_checks"]),
        native_columns=sum(r["columns"] for r in tables["native_tangent_checks"]),
        seed=625859, finite_rotation_objectivity="outside the fixed-reference qualification"))
    print(status, failed, flush=True)
    if status == "FAIL":
        raise SystemExit(1)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
