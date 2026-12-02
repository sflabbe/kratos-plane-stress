"""Compatible rigid-motion and deformation covariance controls."""
import json
import sys
from pathlib import Path

import numpy as np

from history import compare_layer_path
from kratos_section import E, NU, SMA, RefSection, elastic_section_matrix
from section import FY, H, PROJECTED, S, write_rows
from shell import Fixture, L, NPTS, W, Z, observations, rotation_quaternions, section_history, trace_module
from verification.scientific_reference import modal_be_step

FORCE = FY * H * L
MOMENT = FORCE * L
FORCE_TOL = 1e-10 * FORCE
MOMENT_TOL = 1e-10 * MOMENT
ORIENTATION_TOL = 1e-12


def maxabs(v):
    return float(np.max(np.abs(v)))


def skew(v):
    x, y, z = v
    return np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])


def rotation(axis, angle):
    axis = np.asarray(axis) / np.linalg.norm(axis)
    m = skew(axis)
    return np.eye(3) + np.sin(angle)*m + (1.-np.cos(angle))*(m @ m)


def quat_matrix(quaternion):
    v, w = quaternion[:3], quaternion[3]
    return np.eye(3) + 2. * w * skew(v) + 2. * (skew(v) @ skew(v))


def rotation_vector(R):
    sin_v = .5 * np.array([R[2,1] - R[1,2], R[0,2] - R[2,0], R[1,0] - R[0,1]])
    sine = np.linalg.norm(sin_v)
    angle = np.arctan2(sine, (np.trace(R) - 1.) / 2.)
    return sin_v * (angle / sine) if sine else sin_v


def measure(fixture, native, law, drilling_factor, refs, prior_ep):
    text = native.snapshot(fixture.mp).decode("ascii")
    q, drill = next(observations(fixture, native, text))
    stiffness = np.asarray(elastic_section_matrix(H, np.sqrt(2.) * L))
    vm = np.array([list(next(iter(fixture.mp.Elements)).CalculateOnIntegrationPoints(var, fixture.mp.ProcessInfo))
                   for var in (SMA.VON_MISES_STRESS_TOP_SURFACE, SMA.VON_MISES_STRESS_MIDDLE_SURFACE,
                               SMA.VON_MISES_STRESS_BOTTOM_SURFACE)])
    if law == PROJECTED:
        history = next(section_history(text, len(q), 1))
        rr = []
        for gp, (ref, strain) in enumerate(zip(refs, q)):
            prior_ep[gp], _, r, _ = compare_layer_path(ref, history, gp, strain, prior_ep[gp])
            rr.append(r)
        r = np.array(rr)
        stress = history["stress"]
    else:
        history = None
        r = q @ stiffness.T
        material = stiffness[:3, :3] / H
        stress = (q[:, None, :3] + Z[None, :, None] * q[:, None, 3:6]) @ material.T
    diagnostic_stress = stress
    if fixture.family == "MITC4":
        # MITC4 CalculateOnConstitutiveLaw leaves USE_ELEMENT_PROVIDED_STRAIN
        # unset. Both inner laws then recover GL strain from wrapper F.
        layer_q = q[:, None, :3] + Z[None, :, None] * q[:, None, 3:6]
        x, y, g = np.moveaxis(layer_q, -1, 0)
        gl = layer_q + .5 * np.stack((x*x + .25*g*g, y*y + .25*g*g, g*(x+y)), axis=-1)
        if law == PROJECTED:
            diagnostic_stress = np.array([
                [modal_be_step(s, e, target, E, NU, FY)["stress"] for s, e, target in zip(s_gp, e_gp, gl_gp)]
                for s_gp, e_gp, gl_gp in zip(stress, history["strain"], gl)])
        else:
            diagnostic_stress = gl @ material.T
    direct_vm = np.sqrt(diagnostic_stress[:,:,0]**2 - diagnostic_stress[:,:,0]*diagnostic_stress[:,:,1] +
                        diagnostic_stress[:,:,1]**2 + 3*diagnostic_stress[:,:,2]**2)[:, [0, 2, 4]].T
    assert maxabs(vm - direct_vm) < 1e-4, (fixture.family, law, vm, direct_vm)
    quaternions = rotation_quaternions(text, fixture.node_count)
    drilling = {}
    if fixture.family == "CSDSG3":
        drilling["drilling_membrane_contribution_strain"] = maxabs(drill)
    elif law != PROJECTED or maxabs(stress) < FY / 2:
        # Elastic branch only. Ddrill includes Gauss dA in CalculateAll.
        drill_modulus = .2 * (stiffness[0,0] - 2*stiffness[0,1] + stiffness[1,1] + stiffness[2,2])
        drilling["max_drill_gp_moment_scale_N_mm"] = maxabs(drill) * drill_modulus * drilling_factor * L**2/4
    energy = .5 * float(np.einsum("ij,ij->", r, q)) * (L**2 / len(q))
    if fixture.family == "CSDSG3":
        energy *= .5
    return q, r, stress, history, vm, quaternions, energy, drilling


def run_motion(family, law, native, trajectory, convention="incremental_log", drilling=None, presync=False):
    fixture = Fixture(family, law, True, drilling=drilling)
    count = fixture.node_count
    refs = [RefSection("modal", H, NPTS, np.sqrt(2.) * L) for _ in range(count)]
    ep = np.zeros((count, NPTS, 4))
    Rprev, rv = np.eye(3), np.zeros(3)
    for step, (R, translation, stretch) in enumerate(trajectory, 1):
        if convention == "incremental_log":
            rv += rotation_vector(R @ Rprev.T)
        elif convention == "absolute_log":
            rv = rotation_vector(R)
        elif convention != "fixed_zero":
            raise ValueError(convention)
        Rprev = R

        def field(X, _):
            return R @ (stretch @ X) + translation - X, rv

        reactions = fixture.step(step, field, preassemble_compatible=presync)
        q, r, stress, history, vm, quats, energy, drill = measure(
            fixture, native, law, .1 if drilling is None else drilling, refs, ep)
        xyz = np.array([[n.X, n.Y, n.Z] for n in fixture.mp.Nodes])
        target = np.array([R @ (stretch @ np.array([n.X0, n.Y0, n.Z0])) + translation for n in fixture.mp.Nodes])
        orientation_error = maxabs(np.asarray([quat_matrix(v) for v in quats]) - R)
        xyz_error = maxabs(xyz - target)
        assert xyz_error < 1e-12
        rhs = fixture.residuals()
        assert maxabs(reactions[:, :3] + rhs[:, :3]) < FORCE_TOL
        assert maxabs(reactions[:, 3:] + rhs[:, 3:]) < MOMENT_TOL
        yield dict(position_error_mm=xyz_error, orientation_matrix_error=orientation_error,
                   prescribed_rotation_dof_rad=rv.tolist(), physical_quaternion_xyzw=quats.tolist(),
                   rotation_matrix=R, q=q, r=r, stress=stress, history=history, vm=vm,
                   reactions=reactions, rhs=rhs, pre_rhs=fixture.rhs_before_rotation_update,
                   energy_N_mm=energy, drill=drill)


def trajectory(mode, amplitude, n, translation):
    axis = [1., 0., 0.] if mode == "out_of_plane" else [0., 0., 1.]
    for i in range(1, (2*n if mode == "inverse" else n) + 1):
        t = i/n
        if mode == "noncommuting":
            R = rotation([1., 0., 0.], amplitude * min(t*2, 1.))
            R = rotation([0., 0., 1.], amplitude * max(0., t*2-1.)) @ R
        else:
            angle = 0. if mode == "translation" else amplitude * (min(t, 2.-t) if mode == "inverse" else t)
            R = rotation(axis, angle)
        c = t * translation if mode in ("translation", "combined") else np.zeros(3)
        yield R, c, np.eye(3)


def rigid_rows(family, law, native, mode, amplitude, n, translation, convention, drilling, presync):
    expected_compatible = convention == "incremental_log"
    path = trajectory(mode, amplitude, n, translation)
    for step, m in enumerate(run_motion(family, law, native, path, convention, drilling, presync), 1):
        f, moment = maxabs(m["reactions"][:, :3]), maxabs(m["reactions"][:, 3:])
        strain = maxabs(m["q"] * S)
        stress = maxabs(m["stress"])
        plastic = maxabs(m["history"]["plastic"]) if m["history"] is not None else None
        alpha = maxabs(m["history"]["alpha"]) if m["history"] is not None else None
        passed = (m["orientation_matrix_error"] < ORIENTATION_TOL and f < FORCE_TOL and moment < MOMENT_TOL
                  and strain < 1e-12 and stress < 1e-4 and (plastic is None or plastic == alpha == 0.)
                  and abs(m["energy_N_mm"]) < FORCE_TOL * L)
        if expected_compatible:
            status = "PASS" if passed else "UNRESOLVED"
        else:
            status = {"fixed_zero": "ROTATION_CONSTRAINED_DIAGNOSTIC",
                      "absolute_log": "ABSOLUTE_LOG_DIAGNOSTIC"}[convention]
        yield dict(family=family, law=law, case=mode, amplitude_rad=amplitude, increments_per_leg=n, step=step,
                   convention=convention, scheme_callback_before_solve=presync, drilling_factor=drilling,
                   status=status,
                   maximum_membrane_strain=maxabs(m["q"][:, :3]), maximum_curvature_per_mm=maxabs(m["q"][:, 3:6]),
                   maximum_shear_strain=maxabs(m["q"][:, 6:]), maximum_membrane_N_per_mm=maxabs(m["r"][:, :3]),
                   maximum_bending_N_mm_per_mm=maxabs(m["r"][:, 3:6]), maximum_shear_N_per_mm=maxabs(m["r"][:, 6:]),
                   maximum_material_stress_MPa=stress, maximum_public_surface_mises_MPa=maxabs(m["vm"]),
                   maximum_committed_plastic_strain=plastic, maximum_equivalent_plastic_strain=alpha,
                   committed_history_status="restart snapshot" if plastic is not None else "elastic law has no plastic history",
                   maximum_translational_reaction_N=f, maximum_rotational_reaction_N_mm=moment,
                   reaction_N_over_F_scale=f/FORCE, reaction_N_mm_over_M_scale=moment/MOMENT,
                   maximum_translational_rhs_N=maxabs(m["rhs"][:, :3]),
                   maximum_rotational_rhs_N_mm=maxabs(m["rhs"][:, 3:]),
                   maximum_predictor_translational_rhs_N=maxabs(m["pre_rhs"][:, :3]),
                   maximum_predictor_rotational_rhs_N_mm=maxabs(m["pre_rhs"][:, 3:]),
                   energy_equivalent_N_mm=m["energy_N_mm"],
                   drilling_membrane_contribution_strain=m["drill"].get("drilling_membrane_contribution_strain"),
                   maximum_mitc_drill_gp_coefficient_times_strain_N_mm=m["drill"].get("max_drill_gp_moment_scale_N_mm"),
                   generalized_strain_by_gp=m["q"].tolist(), section_resultants_by_gp=m["r"].tolist(),
                   stresses_MPa_by_gp_and_layer=m["stress"].tolist(), reactions_by_node=m["reactions"].tolist(),
                   internal_rhs_by_node=m["rhs"].tolist(),
                   **{key: m[key] for key in ("position_error_mm", "orientation_matrix_error",
                                             "prescribed_rotation_dof_rad", "physical_quaternion_xyzw")})


def covariance(family, law, native, deck):
    strain_path = deck["projected_membrane_strains" if law == PROJECTED else "elastic_membrane_strains"]
    reference = [(np.eye(3), np.zeros(3), np.diag([1.+ex, 1.+ey, 1.])) for ex,ey in strain_path]
    rotated = [(rotation(deck["axis"], a), c, stretch) for a, (_, c, stretch) in zip(deck["angles_rad"], reference)]
    original = run_motion(family, law, native, reference)
    superposed = run_motion(family, law, native, rotated)
    for step, (a, b) in enumerate(zip(original, superposed), 1):
        R = b["rotation_matrix"]
        err_q, err_r = np.abs(a["q"] - b["q"]), np.abs(a["r"] - b["r"])
        err_sig = maxabs(a["stress"] - b["stress"])
        err_f = maxabs(b["reactions"][:, :3] - a["reactions"][:, :3] @ R.T)
        err_m = maxabs(b["reactions"][:, 3:] - a["reactions"][:, 3:] @ R.T)
        alpha = err_ep = err_alpha = err_dissipation = None
        if a["history"] is not None:
            alpha = maxabs(b["history"]["alpha"])
            err_ep = maxabs(a["history"]["plastic"] - b["history"]["plastic"])
            err_alpha = maxabs(a["history"]["alpha"] - b["history"]["alpha"])
            err_dissipation = maxabs(a["history"]["dissipation"] - b["history"]["dissipation"])
            assert step < 3 or alpha > 1e-4
        passed = (maxabs(err_q * S) < 1e-12 and err_sig <= 1e-4 and
                  np.all(err_r <= 1e-4*np.array([sum(W)]*3 + [W @ np.abs(Z)]*3 + [sum(W)]*2)) and
                  err_f < FORCE_TOL and err_m < MOMENT_TOL and b["orientation_matrix_error"] < ORIENTATION_TOL and
                  (alpha is None or max(err_ep, err_alpha) < 1e-12))
        yield dict(family=family, law=law, step=step, angle_rad=deck["angles_rad"][step-1],
                   orientation_matrix_error=b["orientation_matrix_error"], max_scaled_strain_difference=maxabs(err_q*S),
                   N_error_N_per_mm=maxabs(err_r[:, :3]), M_error_N_mm_per_mm=maxabs(err_r[:, 3:6]),
                   V_error_N_per_mm=maxabs(err_r[:, 6:]), stress_error_MPa=err_sig,
                   public_surface_mises_covariance_error_MPa=maxabs(a["vm"]-b["vm"]),
                   rotated_nodal_force_error_N=err_f, rotated_nodal_moment_error_N_mm=err_m,
                   force_error_over_scale=err_f/FORCE, moment_error_over_scale=err_m/MOMENT,
                   max_plastic_history_difference=err_ep, max_equivalent_plastic_strain_difference=err_alpha,
                   plastic_dissipation_difference_MPa=err_dissipation, max_equivalent_plastic_strain=alpha,
                   history_status="direct restart snapshot" if alpha is not None else "elastic law",
                   reference_q_by_gp=a["q"].tolist(), rotated_q_by_gp=b["q"].tolist(),
                   reference_resultants_by_gp=a["r"].tolist(), rotated_resultants_by_gp=b["r"].tolist(),
                   status="PASS" if passed else "UNRESOLVED")


def rotation_campaign(out, native, deck, families):
    linear, projected = deck["elastic_law"], deck["projected_law"]
    translation = np.array(deck["translation_mm"])
    rigid, refinement, cov = [], [], []
    for family in families:
        for law, angles in ((linear, deck["rotation_amplitudes_rad"]), (projected, [deck["projected_amplitude_rad"]])):
            for mode in ("translation", "in_plane", "out_of_plane", "combined", "inverse", "noncommuting"):
                for angle in ([0.] if mode == "translation" else angles):
                    rigid.extend(rigid_rows(family, law, native, mode, angle, deck["standard_increments"],
                                            translation, "incremental_log", None, False))
        for mode, convention, drill, presync in (
            ("in_plane", "incremental_log", None, False),
            ("out_of_plane", "incremental_log", None, False),
            ("out_of_plane", "incremental_log", None, True),
            ("in_plane", "fixed_zero", None, False),
            ("noncommuting", "absolute_log", None, False),
        ) + ((("in_plane", "fixed_zero", 0., False),) if family == "MITC4" else ()):
            for n in deck["refinement_increments"]:
                rows = list(rigid_rows(family, linear, native, mode, .6, n, translation, convention, drill, presync))
                max_field = lambda key: max(r[key] for r in rows)
                refinement.append(dict(family=family, case=mode, convention=convention, increments=n,
                                       scheme_callback_before_solve=presync, drilling_factor=drill,
                                       maximum_predictor_force_N=max_field("maximum_predictor_translational_rhs_N"),
                                       maximum_predictor_moment_N_mm=max_field("maximum_predictor_rotational_rhs_N_mm"),
                                       maximum_accepted_force_N=max_field("maximum_translational_reaction_N"),
                                       maximum_accepted_moment_N_mm=max_field("maximum_rotational_reaction_N_mm"),
                                       final_force_N=rows[-1]["maximum_translational_reaction_N"],
                                       final_moment_N_mm=rows[-1]["maximum_rotational_reaction_N_mm"],
                                       maximum_orientation_matrix_error=max_field("orientation_matrix_error"),
                                       status=next((r["status"] for r in rows if r["status"] != "PASS"), "PASS")))
                rigid.extend(rows)
    passed = all(row["status"] != "UNRESOLVED" for row in rigid)
    if passed:
        for family in families:
            for law in (linear, projected):
                cov.extend(covariance(family, law, native, deck["covariance"]))
    else:
        cov.append(dict(status="GATED", reason="At least one compatible rigid-motion control remains unresolved"))
    write_rows(out, "rigid_motion_checks.csv", rigid)
    write_rows(out, "rotation_refinement.csv", refinement)
    write_rows(out, "rotation_covariance.csv", cov)
    print("compatible rigid motion:", passed, "covariance:", sorted({x["status"] for x in cov}))
    if not passed or any(row["status"] != "PASS" for row in cov):
        raise SystemExit(1)


if __name__ == "__main__":
    deck = json.loads(Path(sys.argv[3]).read_text(encoding="utf-8"))
    families = [sys.argv[4]] if len(sys.argv) > 4 else deck["families"]
    assert set(families) <= set(deck["families"])
    rotation_campaign(Path(sys.argv[1]), trace_module(sys.argv[2]), deck, families)
