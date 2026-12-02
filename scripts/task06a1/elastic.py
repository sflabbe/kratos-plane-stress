"""Verify the linear section and identify the historical StVK discrepancy."""
import sys
from pathlib import Path

import numpy as np

from kratos_section import KM, G_MOD, SectionNative, elastic_section_matrix, quadrature, stenberg_factor
from section import BLOCKS, C, H, H_MAX, S, STVK, comparisons, state, write_rows

LINEAR = "LinearElasticPlaneStress2DLaw"


def tensor(s):
    return np.array([[s[0], s[2]], [s[2], s[1]]])


def vec(t):
    return np.array([t[0, 0], t[1, 1], t[0, 1]])


def stvk_reference(q, linear):
    # F = I + small strain, GL = (F.T F - I)/2, S_PK2 = C : GL.
    # The returned matrix is the material push-forward C/J. The total
    # derivative of sigma(F(q)) has additional F and J derivatives.
    resultants, tangent = np.zeros(8), np.zeros((8, 8))
    for z, w in zip(*quadrature(5, H)):
        strain = q[:3] + z * q[3:6]
        F = np.eye(2) + tensor(strain * [1, 1, .5])
        J = np.linalg.det(F)
        gl = vec((F.T @ F - np.eye(2)) / 2) * [1, 1, 2]
        stress = vec(F @ tensor(C @ gl) @ F.T) / J
        L = np.hstack((np.eye(3), z * np.eye(3), np.zeros((3, 2))))
        D = np.empty((3, 3))
        for j, spatial in enumerate(np.eye(3)):
            spatial = tensor(spatial * [1, 1, .5])
            material = vec(F.T @ spatial @ F) * [1, 1, 2]
            D[:, j] = vec(F @ tensor(C @ material) @ F.T) / J
        resultants += w * L.T @ stress
        tangent += w * L.T @ D @ L
    resultants[6:] = (linear @ q)[6:]
    tangent[6:, 6:] = linear[6:, 6:]
    return resultants, tangent


def elastic_campaign(out):
    assert KM.KratosGlobals.GetConstitutiveLaw("LinearPlaneStress") is None
    rows = []
    cases = {"membrane_xx": state(ex=1.), "membrane_shear": state(g=1.),
             "equibiaxial": state(ex=1., ey=1.), "bending_xx": state(kx=1.),
             "bending_yy": state(ky=1.), "twisting": state(kt=1.),
             "mixed": state(.7, -.4, .3, .5, .2, -.6, .3, -.9),
             "shear_yz": state(gy=1.), "shear_xz": state(gx=1.)}
    for name in (LINEAR, STVK):
        sec = SectionNative(name)
        K = np.array(elastic_section_matrix(H, H_MAX))
        scaled = K / np.outer(S, S)
        for amplitude in (1e-3, 1e-4, 1e-5, 1e-6, 1e-7):
            for label, direction in cases.items():
                # The historical values used the same numerical amplitude for
                # strain and curvature (physical q). Keep that input here.
                q = amplitude * direction
                r, t = sec.response(q)
                t = np.array(t)
                expected_r, expected_t = (K @ q, K) if name == LINEAR else stvk_reference(q, K)
                err = np.abs(r - expected_r)
                de = (t - expected_t) / np.outer(S, S)
                exact_error = np.linalg.norm(de) / np.linalg.norm(scaled)
                linear_error = np.linalg.norm((t - K) / np.outer(S, S)) / np.linalg.norm(scaled)
                historical = np.max(np.abs(t - K)) / np.max(np.abs(K))
                assert exact_error < 1e-12
                assert max(err) < 1e-8
                # Distinguish the returned material tangent from d(sigma(F(q)))/dq.
                d = 3e-7
                fd = np.column_stack([(np.subtract(sec.response(q + d*v/S, False)[0],
                                                   sec.response(q - d*v/S, False)[0]))
                                      / (2*d*S) for v in np.eye(8)])
                derivative_error = np.linalg.norm(fd - t / np.outer(S, S)) / np.linalg.norm(scaled)
                if name == LINEAR:
                    assert derivative_error < 1e-6
                rows.append(dict(law=name, case=label, amplitude=amplitude,
                                 membrane_error_N_per_mm=max(err[:3]), bending_error_N_mm_per_mm=max(err[3:6]),
                                 shear_error_N_per_mm=max(err[6:]), scaled_tangent_error=exact_error,
                                 scaled_difference_from_linear=linear_error,
                                 legacy_unscaled_max_entry_difference=historical,
                                 central_FD_vs_returned_tangent=derivative_error,
                                 shear_factor=stenberg_factor(H, H_MAX), G_MPa=G_MOD,
                                 shear_stiffness_yz_N_per_mm=t[6, 6], shear_stiffness_xz_N_per_mm=t[7, 7],
                                 coupling_norm_N_per_mm=np.linalg.norm((t / np.outer(S, S))[:3, 3:6]),
                                 status="PASS" if name == LINEAR else "STRESS_AND_PUSH_FORWARD_PASS")
                            | comparisons(t / np.outer(S, S), expected_t / np.outer(S, S), np.linalg.norm(scaled)))
    write_rows(out, "section_elastic_comparison.csv", rows)
    print("linear and StVK response controls passed")


if __name__ == "__main__":
    elastic_campaign(Path(sys.argv[1]))
