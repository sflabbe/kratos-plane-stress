"""Section trials and derivatives from fixed, independently advanced histories."""
import csv
import sys
from pathlib import Path

import numpy as np

from kratos_section import (D_PLANE, E, FY, G_MOD, INNER_LAWS, NU, RefSection,
                            SectionNative, elastic_section_matrix, stenberg_factor)

H = 2.0
H_MAX = np.sqrt(2.0)
S = np.array([1., 1., 1., H, H, H, 1., 1.])
PROJECTED = INNER_LAWS["P"][0]
STVK = INNER_LAWS["E"][0]
C = np.array([[D_PLANE, NU * D_PLANE, 0],
              [NU * D_PLANE, D_PLANE, 0], [0, 0, G_MOD]])
COMPLIANCE = np.linalg.inv(C)
P = np.array([[2/3, -1/3, 0], [-1/3, 2/3, 0], [0, 0, 2.]])
BLOCKS = {"A": (slice(3), slice(3)), "B": (slice(3), slice(3, 6)),
          "BT": (slice(3, 6), slice(3)), "D": (slice(3, 6), slice(3, 6)),
          "shear": (slice(6, 8), slice(6, 8)),
          "inplane_to_shear": (slice(6, 8), slice(6)),
          "shear_to_inplane": (slice(6), slice(6, 8))}


def write_rows(out, filename, rows):
    with (out / filename).open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def state(ex=0., ey=0., g=0., kx=0., ky=0., kt=0., gy=0., gx=0.):
    return np.array([ex, ey, g, kx, ky, kt, gy, gx])


def derivatives(ref, target):
    assembled = np.zeros((8, 8))
    for z, w, step in zip(ref.coords, ref.weights, layers(ref, target)):
        L = np.hstack((np.eye(3), z * np.eye(3), np.zeros((3, 2))))
        D = C
        if step["plastic"]:
            # eps - eps_p(old) = (C^-1 + kappa P) sigma;
            # sigma.T P sigma = 2 FY^2/3. Eliminate d(kappa).
            T = np.linalg.inv(COMPLIANCE + step["kappa"] * P)
            normal = T @ P @ step["stress"]
            D = T - np.outer(normal, normal) / (np.array(step["stress"]) @ P @ normal)
        assembled += w * L.T @ D @ L
    assembled[6:, 6:] = np.eye(2) * H * ref.stenberg * G_MOD
    return assembled


def layers(ref, target):
    return [point.response(ref.layer_strain(target, z))[1]
            for point, z in zip(ref.layers, ref.coords)]


def branch(steps):
    return "".join("P" if step["plastic"] else "E" for step in steps)


def flow_angle(a, b):
    # Frobenius inner product of the full 3D plastic strain increment tensors.
    weight = [1., 1., 1., np.sqrt(2.)]
    a, b = np.multiply(a, weight), np.multiply(b, weight)
    return np.degrees(np.arccos(np.clip(a @ b / (np.linalg.norm(a) * np.linalg.norm(b)), -1, 1)))


def comparisons(actual, reference, scale):
    return {f"{name}_abs_N_per_mm": np.linalg.norm((actual - reference)[block])
            for name, block in BLOCKS.items()} | {
        f"{name}_relative": np.linalg.norm((actual - reference)[block]) /
        (np.linalg.norm(reference[block]) if np.linalg.norm(reference[block]) > scale * 1e-12 else scale)
        for name, block in BLOCKS.items()}


def tangent_campaign(out):
    asymmetric = state(.00185, -.00012, .00031, .0014, -.0002, .00025)
    cases = {
        "fully_elastic": ([state(ex=.00015)], state(.00035, -.00016, .0002, .00035, gy=.0002), "EEEEE"),
        "uniform_plastic": ([state(ex=.0022)], state(.0035, .0002, .00015, gy=.0003), "PPPPP"),
        "symmetric_partial_bending": ([state(kx=.0018)], state(kx=.0024, kt=.0002, gx=.0003), "PPEPP"),
        "asymmetric_plastic": ([.75 * asymmetric], asymmetric, "PPPPE"),
        "nonproportional": ([state(.0026, -.0003, .0003, .0011)],
                            state(.0017, .0017, .0029, .0012, .0005, .0011, .00041, -.0001), "PPPPP"),
        "elastic_unloading": ([.75 * asymmetric, asymmetric], .82 * asymmetric, "EEEEE"),
    }
    results, coverage, matrices = [], [], []
    for name, (history, target, expected) in cases.items():
        sec, ref = SectionNative(PROJECTED), RefSection("modal")
        committed_steps = []
        for i, q in enumerate(history, 1):
            sec.init_step(q, i)
            sec.response(q)
            committed_steps.append(layers(ref, q))
            sec.commit(q)
            ref.commit(q)
        sec.init_step(target, len(history) + 1)
        steps = layers(ref, target)
        actual_branch = branch(steps)
        print(name, "committed", [branch(x) for x in committed_steps],
              "trial", actual_branch, "q_trial", [round(x["q_trial"], 4) for x in steps])
        assert actual_branch == expected, (name, expected, actual_branch)
        angles = [flow_angle(previous["dep"], current["dep"])
                  if previous["plastic"] and current["plastic"] else None
                  for previous, current in zip(committed_steps[-1], steps)]
        if name == "nonproportional":
            assert max(a for a in angles if a is not None) > 30.
        native_r, tangent = sec.response(target)
        ref_r, _ = ref.trial(target)
        delta = np.abs(np.subtract(native_r, ref_r))
        tol = np.array([sum(ref.weights)] * 3 +
                       [sum(w * abs(z) for w, z in zip(ref.weights, ref.coords))] * 3 +
                       [sum(ref.weights)] * 2) * 1e-4
        assert np.all(delta <= tol)
        analytic = np.asarray(tangent) / np.outer(S, S)
        independent = derivatives(ref, target) / np.outer(S, S)
        scale = np.linalg.norm(independent)
        coupling = np.linalg.norm(independent[:3, 3:6])
        symmetry = np.linalg.norm(analytic - analytic.T) / scale
        assert symmetry < 1e-12
        assert np.linalg.norm(analytic - independent) / scale < 1e-6
        if name == "asymmetric_plastic":
            assert coupling / scale > .01
            assert comparisons(analytic, independent, scale)["B_relative"] < 1e-6
        for i, j in np.ndindex(8, 8):
            matrices.append(dict(case=name, row=i, column=j, native=float(analytic[i, j]),
                                 modal_reference=float(independent[i, j])))
        row_info = dict(case=name, target_q=target.tolist(), history_q=[q.tolist() for q in history],
                        branches=actual_branch, scale_N_per_mm=scale, symmetry_relative=symmetry,
                        coupling_norm_N_per_mm=coupling, membrane_error_N_per_mm=max(delta[:3]),
                        bending_error_N_mm_per_mm=max(delta[3:6]), shear_error_N_per_mm=max(delta[6:]),
                        max_resultant_error_over_tolerance=max(delta / tol))
        results.append(row_info | dict(method="independent_implicit", step_scaled="", valid_columns=8,
                                       relative=np.linalg.norm(analytic - independent) / scale,
                                       worst_column_relative=max(np.linalg.norm(analytic - independent, axis=0) /
                                                                 np.linalg.norm(independent, axis=0)),
                                       all_column_relative=(np.linalg.norm(analytic - independent, axis=0) /
                                                            np.linalg.norm(independent, axis=0)).tolist(),
                                       mixed_direction_relative="") | comparisons(analytic, independent, scale))
        direction = np.array([.7, -.3, .2, -.4, .5, .8, -.3, .4])
        direction /= np.linalg.norm(direction)
        accepted = False
        for d in (1e-4, 3e-5, 1e-5, 3e-6, 1e-6, 3e-7, 1e-7, 3e-8, 1e-8):
            fd = np.zeros((8, 8))
            valid = 0
            for j, v in enumerate([*np.eye(8), direction]):
                plus, minus = target + d * v / S, target - d * v / S
                plus_steps, minus_steps = layers(ref, plus), layers(ref, minus)
                ok = branch(plus_steps) == branch(minus_steps) == actual_branch
                for li, (z, st, sp, sm) in enumerate(zip(ref.coords, steps, plus_steps, minus_steps)):
                    coverage.append(dict(case=name, column=j if j < 8 else "mixed", step_scaled=d,
                                         layer=li, z_mm=z, committed_branches="".join(branch(x)[li] for x in committed_steps),
                                         target_branch=actual_branch[li], q_trial_MPa=st["q_trial"],
                                         plus_branch=branch(plus_steps)[li], minus_branch=branch(minus_steps)[li],
                                         plus_q_trial_MPa=sp["q_trial"], minus_q_trial_MPa=sm["q_trial"],
                                         flow_change_tensor_deg=angles[li], branch_preserving=ok))
                derivative = (np.subtract(sec.response(plus, False)[0], sec.response(minus, False)[0])
                              / (2 * d * S))
                if j < 8:
                    fd[:, j] = derivative
                    valid += int(ok)
                else:
                    mixed = np.linalg.norm(derivative - analytic @ direction) / np.linalg.norm(analytic @ direction)
            relative = np.linalg.norm(fd - analytic) / scale
            column_err = np.linalg.norm(fd - analytic, axis=0) / np.linalg.norm(analytic, axis=0)
            worst = max(column_err)
            block_errors = comparisons(fd, analytic, scale)
            block_worst = max(error for key, error in block_errors.items() if key.endswith("_relative"))
            accepted |= valid == 8 and ok and max(relative, worst, mixed, block_worst) <= 1e-6
            results.append(row_info | dict(method="central_fd" if valid == 8 and ok else "transition_diagnostic",
                                           step_scaled=d, valid_columns=valid, relative=relative,
                                           worst_column_relative=worst, all_column_relative=column_err.tolist(),
                                           mixed_direction_relative=mixed) | block_errors)
        assert accepted, name
        if name == "asymmetric_plastic":
            missing = analytic.copy()
            missing[:3, 3:6] = missing[3:6, :3] = 0.
            error = np.linalg.norm(missing - independent) / scale
            assert error > 1e-6
            results.append(row_info | dict(method="omitted_B_negative_control", step_scaled="", valid_columns=8,
                                           relative=error, worst_column_relative="", all_column_relative="",
                                           mixed_direction_relative="")
                           | comparisons(missing, independent, scale))
    write_rows(out, "section_tangent_comparison.csv", results)
    write_rows(out, "section_tangent_branch_coverage.csv", coverage)
    write_rows(out, "section_tangent_matrices.csv", matrices)


def transition_campaign(out):
    """Deliberately straddle forward loading and unloading at a committed yield state."""
    sec, ref = SectionNative(PROJECTED), RefSection("modal")
    target = state(ex=.003)
    sec.init_step(target)
    sec.response(target)
    sec.commit(target)
    ref.commit(target)
    sec.init_step(target, 2)
    center = np.array(sec.response(target, False)[0])
    rows = []
    for d in (1e-5, 1e-6, 1e-7, 1e-8):
        minus, plus = target - state(ex=d), target + state(ex=d)
        branch_minus, branch_plus = branch(layers(ref, minus)), branch(layers(ref, plus))
        assert branch_minus == "EEEEE" and branch_plus == "PPPPP"
        backward = (center - sec.response(minus, False)[0]) / (d * S)
        forward = (sec.response(plus, False)[0] - center) / (d * S)
        rows.append(dict(perturbation=d, minus_branch=branch_minus, plus_branch=branch_plus,
                         backward_scaled_N_per_mm=backward.tolist(), forward_scaled_N_per_mm=forward.tolist(),
                         relative_jump=np.linalg.norm(forward-backward) / np.linalg.norm(backward),
                         status="INTENTIONAL_TRANSITION_CROSSING"))
    write_rows(out, "section_tangent_transition_checks.csv", rows)


if __name__ == "__main__":
    directory = Path(sys.argv[1])
    tangent_campaign(directory)
    transition_campaign(directory)
