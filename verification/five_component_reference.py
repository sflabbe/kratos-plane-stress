"""Independent full-3D Mandel radial return with prescribed retained strains."""

from dataclasses import dataclass
import math

import numpy as np

RETAINED = np.array([0, 1, 3, 4, 5])
ZZ = 2
SQRT2 = math.sqrt(2.0)
MANDEL_WEIGHTS = np.array([1., 1., 1., SQRT2, SQRT2, SQRT2])
PAIRS = ((0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (0, 2))
I = np.array([1., 1., 1., 0., 0., 0.])
PVOL = np.outer(I, I) / 3.
PDEV = np.eye(6) - PVOL


def expand_engineering(retained, zz):
    """Insert zz into the six-vector (xx, yy, zz, xy, yz, xz)."""
    full = np.empty(6)
    full[RETAINED] = retained
    full[ZZ] = zz
    return full


def engineering_to_mandel(full, *, strain):
    full = np.asarray(full)
    return full / MANDEL_WEIGHTS if strain else full * MANDEL_WEIGHTS


def mandel_to_engineering(mandel, *, strain):
    mandel = np.asarray(mandel)
    return mandel * MANDEL_WEIGHTS if strain else mandel / MANDEL_WEIGHTS


def mandel_to_tensor(mandel):
    tensor = np.empty((3, 3))
    for (i, j), value in zip(PAIRS, mandel / MANDEL_WEIGHTS, strict=True):
        tensor[i, j] = tensor[j, i] = value
    return tensor


def tensor_to_mandel(tensor):
    return np.array([tensor[i, j] for i, j in PAIRS]) * MANDEL_WEIGHTS


def retained_to_tensor(retained, *, strain, zz=0.):
    return mandel_to_tensor(engineering_to_mandel(expand_engineering(retained, zz), strain=strain))


def tensor_to_retained(tensor, *, strain):
    return mandel_to_engineering(tensor_to_mandel(tensor), strain=strain)[RETAINED]


def rotation_operators(angle):
    c, s = math.cos(angle), math.sin(angle)
    rotation = np.array([[c, -s, 0.], [s, c, 0.], [0., 0., 1.]])
    operators = []
    for strain in (True, False):
        columns = []
        for basis in np.eye(5):
            tensor = retained_to_tensor(basis, strain=strain)
            columns.append(tensor_to_retained(rotation @ tensor @ rotation.T, strain=strain))
        operators.append(np.column_stack(columns))
    return rotation, *operators


@dataclass(frozen=True)
class History:
    plastic: np.ndarray
    alpha: float = 0.
    dissipation: float = 0.

    @classmethod
    def virgin(cls):
        return cls(np.zeros(6))


@dataclass(frozen=True)
class Solution:
    strain: np.ndarray
    stress: np.ndarray
    history: History
    delta_alpha: float
    energy: float
    tangent: np.ndarray | None

    @property
    def retained_stress(self):
        return mandel_to_engineering(self.stress, strain=False)[RETAINED]

    @property
    def schur(self):
        tangent = self.tangent
        condensed = tangent[np.ix_(RETAINED, RETAINED)] - np.outer(
            tangent[RETAINED, ZZ], tangent[ZZ, RETAINED]) / tangent[ZZ, ZZ]
        weights = MANDEL_WEIGHTS[RETAINED]
        return condensed / weights[:, None] / weights[None, :]


class Constrained3D:
    def __init__(self, E, nu, fy):
        self.G = E / (2. * (1. + nu))
        self.K = E / (3. * (1. - 2. * nu))
        self.fy = fy
        self.strain_scale = fy / E
        self.elastic = 3. * self.K * PVOL + 2. * self.G * PDEV

    def solve(self, retained, history, *, tangent=False):
        # Solve for the elastic zz strain, translated by the known plastic zz.
        # The scalar target is sigma_zz from a full 3D J2 return.
        elastic_trial = engineering_to_mandel(expand_engineering(retained, 0.), strain=True) - history.plastic
        elastic_trial[ZZ] = 0.
        trace0 = elastic_trial[0] + elastic_trial[1]
        sx, sy, sz, xy, yz, xz = 2. * self.G * (PDEV @ elastic_trial)
        shear_sq = xy * xy + yz * yz + xz * xz
        g23 = 2. * self.G / 3.

        def normal_stress(ezz):
            sd_x = sx - g23 * ezz
            sd_y = sy - g23 * ezz
            sd_z = sz + 2. * g23 * ezz
            q = math.sqrt(1.5 * (sd_x * sd_x + sd_y * sd_y + sd_z * sd_z + shear_sq))
            scale = self.fy / q if q > self.fy else 1.
            return self.K * (trace0 + ezz) + scale * sd_z

        center = -(self.K * trace0 + sz) / (self.K + 2. * g23)
        width = self.strain_scale + abs(center)
        for _ in range(64):
            lower, upper = center - width, center + width
            if normal_stress(lower) <= 0. <= normal_stress(upper):
                break
            width *= 2.
        else:
            raise RuntimeError("The independent 3D thickness solve could not bracket sigma_zz=0")
        for _ in range(80):
            middle = (lower + upper) * 0.5
            if middle == lower or middle == upper:
                break
            if normal_stress(middle) > 0.:
                upper = middle
            else:
                lower = middle
        elastic_trial[ZZ] = min((lower, upper), key=lambda ez: abs(normal_stress(ez)))

        deviator = 2. * self.G * (PDEV @ elastic_trial)
        pressure = self.K * (elastic_trial[0] + elastic_trial[1] + elastic_trial[2])
        q = math.sqrt(1.5 * (deviator @ deviator))
        delta_alpha = 0.
        increment = np.zeros(6)
        stress = pressure * I + deviator
        algorithmic = self.elastic if tangent else None
        if q > self.fy:
            ratio = self.fy / q
            delta_alpha = (q - self.fy) / (3. * self.G)
            increment = delta_alpha * (1.5 / q) * deviator
            stress = pressure * I + ratio * deviator
            if tangent:
                unit = deviator / np.linalg.norm(deviator)
                algorithmic = 3. * self.K * PVOL + 2. * self.G * ratio * (PDEV - np.outer(unit, unit))
        result = History(history.plastic + increment, history.alpha + delta_alpha,
                         history.dissipation + self.fy * delta_alpha)
        return Solution(elastic_trial + history.plastic, stress, result, delta_alpha,
                        0.5 * (stress @ (elastic_trial - increment)), algorithmic)
