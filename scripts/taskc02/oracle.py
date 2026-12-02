"""Independent fixed-reference geometry, Coulomb return, and virtual work."""
import json
from pathlib import Path

import numpy as np

from scripts.taskc01b.reference import intersection, quadrature, shape

ROOT = Path(__file__).resolve().parents[2]
METRICS = json.loads((ROOT / "results/contact_qualification/acceptance_metrics.json").read_text())


def maxabs(value):
    return float(np.max(np.abs(value), initial=0.))


def skew(v):
    x, y, z = v
    return np.array([[0., -z, y], [z, 0., -x], [-y, x, 0.]])


def polygon_moments(polygon):
    if len(polygon) < 3:
        return 0., np.zeros(2)
    points = quadrature(polygon, 2)
    return float(np.sum(points[:, 2])), points[:, 2] @ points[:, :2]


def traction(relative, g0, slip, kn, kt, mu, normal):
    """Local return using the independently derived derivative of cap times direction."""
    projector = np.eye(3)-np.outer(normal, normal)
    gap = g0 + relative @ normal
    pressure = np.maximum(0., -kn*gap)
    elastic = relative @ projector-slip
    predictor = kt*elastic
    norm = np.linalg.norm(predictor, axis=1)
    cap = mu*pressure
    active = gap < 0.
    sliding = active & (norm > cap) & (mu > 0.)
    sticking = active & ~sliding & (mu > 0.)
    tau = np.zeros_like(relative)
    tau[sticking] = predictor[sticking]
    direction = predictor[sliding]/norm[sliding, None]
    tau[sliding] = cap[sliding, None]*direction
    c = active[:, None, None]*kn*np.outer(normal, normal)
    c[sticking] += kt*projector
    c[sliding] += ((kt*cap[sliding]/norm[sliding])[:, None, None] *
                   (projector-direction[:, :, None]*direction[:, None, :])
                   - (mu*kn)*direction[:, :, None]*normal)
    next_slip = slip.copy()
    reset = ~active | (mu == 0.)
    next_slip[reset] = (relative @ projector)[reset]
    if kt:
        next_slip[sliding] = (relative @ projector)[sliding]-tau[sliding]/kt
    branch = np.select((~active, sliding, sticking), (0, 3, 2), default=1)
    return dict(gap=gap, pressure=pressure, predictor=predictor, cap=cap, direction=direction,
                tau=tau, t=tau-pressure[:, None]*normal, c=c, next=next_slip, branch=branch,
                slip_work=np.sum(tau*(next_slip-slip), axis=1), elastic_trial=elastic)


class Contact:
    def __init__(self, slave, master, thickness, separation, penalties, samples=None):
        self.slave = np.asarray(slave)
        self.master = np.asarray(master)
        self.h = thickness
        self.g0 = separation-sum(thickness)/2
        self.n = np.array([0., 0., 1.])
        self.rs = -thickness[0]*self.n/2
        self.rm = thickness[1]*self.n/2
        self.penalties = penalties
        self.polygon, self.area = intersection(self.slave, self.master)
        self.set_samples(quadrature(self.polygon) if samples is None else samples)

    def set_samples(self, samples):
        self.xy = samples[:, :2]
        self.w = samples[:, 2]
        ns = shape(self.slave, self.xy)
        nm = shape(self.master, self.xy)
        blocks = [(ns, self.rs), (-nm, self.rm)]
        maps = [np.einsum("pi,ab->paib", s, np.c_[np.eye(3), -skew(r)]).reshape(len(samples), 3, 6*s.shape[1])
                for s, r in blocks]
        self.B = np.concatenate(maps, axis=2)
        self.slip = np.zeros((len(samples), 3))

    def evaluate(self, q, *, commit=False, tangent=True):
        relative = self.B @ np.asarray(q).ravel()
        local = traction(relative, self.g0, self.slip, *self.penalties, self.n)
        result = dict(**local, relative=relative, rhs=-np.einsum("pai,pa,p->i", self.B, local["t"], self.w))
        if tangent:
            result["lhs"] = np.einsum("pai,pab,pbj,p->ij", self.B, local["c"], self.B, self.w, optimize=True)
        if commit:
            self.slip = local["next"]
        return result


def counts(state):
    return np.bincount(state["branch"], minlength=4).tolist()


def rotation(axis, angle):
    axis = np.asarray(axis, dtype=float)
    w = skew(axis/np.linalg.norm(axis))
    return np.eye(3)+np.sin(angle)*w+(1-np.cos(angle))*(w @ w)


def rhs_and_tangent_scaled(rhs, lhs, length):
    scale = np.tile([1.]*3+[1/length]*3, len(rhs)//6)
    return rhs*scale, lhs*np.outer(scale, scale)
