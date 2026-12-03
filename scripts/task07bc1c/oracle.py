"""Independent drilling potential on the reconstructed C1 geometry."""

import numpy as np

from scripts.task07bb import native as N
from scripts.task07bc1.reference import coefficient, drilling, norm

FACTORS = (0., 1e-4, 1e-3, 5e-3, 1e-2, 2e-2, 5e-2, 1e-1, 2e-1)
NORMAL = np.arange(5, 24, 6)
PHYSICAL = np.setdiff1d(np.arange(24), NORMAL)
DRILL_FLOOR = 0.42


def coefficients(ops, factor, young=N.E, poisson=N.NU, thickness=N.THICKNESS):
    return factor * ops.weights * young * thickness / (2 * (1 + poisson))


def response(ops, u, factor, young=N.E, poisson=N.NU, thickness=N.THICKNESS):
    k = coefficients(ops, factor, young, poisson, thickness)
    q = ops.drill @ u
    r, matrix = drilling(ops, u, k)
    return 0.5 * float(q @ (k * q)), r, matrix


def coefficient_variants(ops, factor, young, poisson, thickness):
    c0 = thickness * N.elastic_matrix((young, poisson))
    _, native = N.NativeSection(thickness, material=(young, poisson, N.FY)).response(np.zeros(8))
    return (coefficients(ops, factor, young, poisson, thickness),
            coefficient(ops, np.broadcast_to(c0, (4, 5, 5)), factor),
            coefficient(ops, np.broadcast_to(native, (4, 8, 8)), factor))


def scaled(ops, matrix):
    return matrix / np.outer(ops.scale, ops.scale)


def work_check(ops, u_a, u_b, factor):
    energy_a, force_a, _ = response(ops, u_a, factor)
    energy_b, force_b, _ = response(ops, u_b, factor)
    work = float(0.5 * (force_a + force_b) @ (u_b - u_a))
    assert abs(energy_b - energy_a - work) <= 1e-12 * max(1., abs(work))
    return energy_b, work, energy_b - energy_a - work


def moment_force(force):
    nodal = force.reshape(-1, 6)
    return dict(max_force_N=float(np.max(np.abs(nodal[:, :3]))),
                max_moment_Nmm=float(np.max(np.abs(nodal[:, 3:]))))


def relaxation(ops, matrix, u):
    local = ops.rotation @ scaled(ops, matrix) @ ops.rotation.T
    krr = local[np.ix_(NORMAL, NORMAL)]
    krp = local[np.ix_(NORMAL, PHYSICAL)]
    kpp = local[np.ix_(PHYSICAL, PHYSICAL)]
    value = (ops.rotation @ (ops.scale * u))[PHYSICAL]
    r_star = -np.linalg.solve(krr, krp @ value)
    relaxed = np.zeros(24)
    relaxed[PHYSICAL] = value
    relaxed[NORMAL] = r_star
    return (ops.rotation.T @ relaxed / ops.scale,
            kpp - krp.T @ np.linalg.solve(krr, krp), krr, norm(krp))
