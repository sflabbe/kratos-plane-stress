"""Independent planar intersection, virtual work and bounded discrete plate reference."""
from fractions import Fraction

import numpy as np

from tests.mortar_segmentation.compare_fixed import area2, clip_polygon


def shape(points, xy):
    a = points[0]
    ab, ad = (points[i] - a for i in (1, -1))
    u, v = np.linalg.solve(np.column_stack((ab, ad)), (xy-a).T)
    if len(points) == 3:
        return np.column_stack((1-u-v, u, v))
    return np.column_stack(((1-u)*(1-v), u*(1-v), u*v, (1-u)*v))


def intersection(slave, master):
    exact = [[tuple(Fraction(float(p)) for p in v) for v in face] for face in (slave, master)]
    polygon = clip_polygon(*exact)
    return np.asarray(polygon, dtype=float), float(abs(area2(polygon))/2)


def quadrature(polygon, order=4):
    """Fan triangulation, followed by a tensor-product Duffy quadrature."""
    roots, weights = np.polynomial.legendre.leggauss(order)
    u, v = np.meshgrid((roots+1)/2, (roots+1)/2, indexing="ij")
    w = np.outer(weights, weights)*(1-u)/4
    result = []
    for b, c in zip(polygon[1:], polygon[2:]):
        a = polygon[0]
        ab, ac = b-a, c-a
        jacobian = abs(ab[0]*ac[1]-ab[1]*ac[0])
        if jacobian > 0.:
            xy = a+u[..., None]*ab+((1-u)*v)[..., None]*ac
            result.extend(np.column_stack((xy.reshape(-1, 2), (jacobian*w).ravel())))
    return np.array(result).reshape(-1, 3)


def rectangle_overlap(a, b):
    return np.prod([max(0., min(max(a[k]), max(b[k])) - max(min(a[k]), min(b[k])))
                    for k in ("xs", "ys")])


class FaceReference:
    def __init__(self, slave, master, normal, slave_h, master_h, material, samples=None):
        self.slave = slave
        self.master = master
        self.normal = np.asarray(normal)
        self.rs = -slave_h/2*self.normal
        self.rm = master_h/2*self.normal
        self.gap0 = (slave[0]-master[0]+self.rs-self.rm) @ self.normal
        self.midgap = (slave[0]-master[0]) @ self.normal
        self.kn, self.kt, self.mu = material
        self.polygon, self.area = intersection(slave[:, :2], master[:, :2])
        self.set_samples(quadrature(self.polygon) if samples is None else samples)

    def set_samples(self, samples):
        self.xy = samples[:, :2]
        self.w = samples[:, 2]
        self.ns = shape(self.slave[:, :2], self.xy)
        self.nm = shape(self.master[:, :2], self.xy)
        self.slip = np.zeros((len(samples), 3))

    def response(self, state, *, commit=False):
        s, m = np.split(state, [len(self.slave)])
        relative = self.ns @ (s[:, :3] + np.cross(s[:, 3:], self.rs))
        relative -= self.nm @ (m[:, :3] + np.cross(m[:, 3:], self.rm))
        gap = self.gap0 + relative @ self.normal
        pressure = np.maximum(0., -self.kn*gap)
        tangent_motion = relative - (relative @ self.normal)[:, None]*self.normal
        predictor = self.kt*(tangent_motion - self.slip)
        mag = np.linalg.norm(predictor, axis=1)
        cap = self.mu*pressure
        active = gap < 0.
        sliding = active & (mag > cap) & (self.mu > 0.)
        sticking = active & ~sliding & (self.mu > 0.)
        tangential = np.zeros_like(relative)
        tangential[sticking] = predictor[sticking]
        tangential[sliding] = (cap[sliding]/mag[sliding])[:, None]*predictor[sliding]
        if commit:
            self.slip[~active] = tangent_motion[~active]
            if self.mu:
                self.slip[sliding] = tangent_motion[sliding] - tangential[sliding]/self.kt
        weighted_force = self.w[:, None]*(pressure[:, None]*self.normal - tangential)
        fs = self.ns.T @ weighted_force
        fm = -self.nm.T @ weighted_force
        rhs = np.r_[np.c_[fs, np.cross(self.rs, fs)], np.c_[fm, np.cross(self.rm, fm)]]
        return dict(rhs=rhs, gap=gap, pressure=pressure, cap=cap, relative=relative,
                    tangential=tangential, predictor=predictor, active=active,
                    sliding=sliding, sticking=sticking)


def discrete_plate(stiffness, load, interpolation, weights, gap0, kn):
    """Small elastic equilibrium oracle using elastic shell K and independent contact assembly."""
    q = np.linalg.solve(stiffness, load)
    for _ in range(20):
        gap = gap0 + interpolation @ q
        active = gap < 0.
        ns = interpolation[active]
        w = weights[active]
        q = np.linalg.solve(stiffness + kn*(ns.T*w) @ ns, load - kn*gap0*(ns.T @ w))
        trial_gap = gap0 + interpolation @ q
        if np.array_equal(active, trial_gap < 0.):
            return q, float(weights @ np.maximum(0., -kn*trial_gap))
    raise ArithmeticError("Discrete plate active set did not stabilize")


def prescribed_states(data, step, points, sides):
    result = []
    for xyz, side in zip(points, sides):
        upper = side == 2
        omega = step.get("rigid", step.get("slave_rigid") if upper else None)
        linear = step.get("slave_u", [0.]*3) if upper else [0.]*3
        rotation = step.get("slave_r" if upper else "master_r", [0.]*3)
        if omega is not None:
            linear = np.asarray(linear) + np.cross(omega, xyz)
            rotation = omega
        result.append([*linear, *rotation])
    return np.asarray(result)
