"""Independent material/section equilibrium and analytical structural references."""
from math import cos, pi, sin, sqrt

import numpy as np

from definitions import DP, E, FY, G, NU, scales
from verification.scientific_reference import modal_be_step, ps_elastic, q_of


def rule(h, n):
    if n < 3 or n % 2 == 0:
        raise ValueError("This comparison uses odd composite-Simpson point counts >= 3")
    z = np.linspace(h/2, -h/2, n)
    weights = np.array([1] + [4 if i % 2 else 2 for i in range(1, n-1)] + [1])
    return z, weights * h / weights.sum()


def bracketed(residual, low, high, tolerance):
    if residual(low) > 0 or residual(high) < 0:
        raise ValueError("Section equilibrium lies outside the bracket")
    for _ in range(60):
        middle = (low + high) / 2
        value = residual(middle)
        if abs(value) <= tolerance:
            return middle
        if value > 0:
            high = middle
        else:
            low = middle
    raise RuntimeError("Independent section equilibrium did not reach tolerance")


class LayerHistory:
    def __init__(self, count, elastic=False):
        self.strain = np.zeros((count, 3))
        self.stress = np.zeros_like(self.strain)
        self.plastic = np.zeros((count, 4))
        self.alpha = np.zeros(count)
        self.elastic = elastic

    def trial(self, strains):
        if self.elastic:
            return np.array([ps_elastic(e, E, NU) for e in strains]), None
        steps = [modal_be_step(s, e0, e, E, NU, FY)
                 for s, e0, e in zip(self.stress, self.strain, strains)]
        return np.array([v["stress"] for v in steps]), steps

    def commit(self, strain):
        self.stress, steps = self.trial(strain)
        self.strain = strain.copy()
        if steps is not None:
            self.alpha += [v["dalpha"] for v in steps]
            self.plastic += [v["dep"] for v in steps]


class StructuralReference:
    def __init__(self, case, law, layers):
        self.case = case
        self.elastic = law == "E"
        self.length, self.width, self.h, self.ky, self.my = scales(case)
        self.z, self.weights = rule(self.h, layers)
        self.layers = LayerHistory(layers, self.elastic)

    def advance(self, commands):
        axial, extension, shear, rotation, moment, pressure = commands
        L, b, h = self.length, self.width, self.h
        if self.case == "P01":
            k = pi/L
            D = DP*h**3/12
            return {"ref_W_mm": pressure/(4*D*k**4),
                    "ref_mindlin_W_mm": pressure/(4*D*k**4) + pressure/(2*k*k*(5/6)*G*h),
                    "ref_Fz_N": pressure*(2*L/pi)**2}
        if self.case.startswith("M"):
            p = self.layers.plastic[0]
            if self.case == "M01F":
                sx = axial / (b*h)
                ex = sx/E
            else:
                ex = extension/L
                sx = E*(ex-p[0])
            multiplier = 0.
            if not self.elastic and q_of((sx, 0., shear)) > FY:
                sx = np.copysign(sqrt(FY**2-3*shear**2), sx)
                multiplier = (ex-p[0]-sx/E)/(2*sx/3)
            ey = -NU*sx/E + p[1] - multiplier*sx/3
            gamma = shear/G + 2*(p[3] + multiplier*shear)
            strain = np.tile([ex, ey, gamma], (len(self.z), 1))
            self.layers.commit(strain)
            return dict(ref_Fx_N=sx*b*h, ref_U_mm=ex*L, ref_V_mm=ey*b,
                        ref_shear_tip_mm=gamma*L, ref_k_per_mm=0.)

        def strain(ex, curvature):
            return np.column_stack((ex + self.z*curvature, self.z*0, self.z*0))

        def resultants(ex, curvature):
            stress, _ = self.layers.trial(strain(ex, curvature))
            return b * (self.weights @ stress[:, 0]), b * ((self.weights*self.z) @ stress[:, 0])

        k = rotation/L
        if self.case == "CRB":
            k = bracketed(lambda v: resultants(0., v)[1]-moment, -.03, .03, 1e-8)
        ex = 0.
        if self.case == "B02":
            ex = bracketed(lambda v: resultants(v, k)[0]-axial, -.05, .05, 1e-8)
        n, m = resultants(ex, k)
        delta = 1e-8
        coupling = (resultants(ex, k+delta)[0]-resultants(ex, k-delta)[0])/(2*delta)
        self.layers.commit(strain(ex, k))
        tip_x, tip_z = ex*L, -k*L**2/2
        if self.case == "CRB" and abs(k) > 1e-12:
            tip_x = sin(k*L)/k-L
            tip_z = (cos(k*L)-1)/k
        return dict(ref_Fx_N=n, ref_My_Nmm=m, ref_k_per_mm=k, ref_Ry_rad=k*L,
                    ref_W_mm=tip_z, ref_U_mm=tip_x, ref_dN_dk_Nmm=coupling)
