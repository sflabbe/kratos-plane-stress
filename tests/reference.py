"""Independent closed-form special cases (no Kratos dependency)."""
import math


def von_mises(stress):
    x, y, t = stress
    return math.sqrt(x*x - x*y + y*y + 3*t*t)


def elastic_stress(strain, e=210000., nu=.3):
    x, y, g = strain
    c = e/(1-nu*nu)
    return c*(x+nu*y), c*(y+nu*x), e*g/(2*(1+nu))


def nent_axis(ex, ey, e=210000., nu=.3):
    """Exact NENT for diagonal strains; no shear or spectral algorithm."""
    if min(ex, ey) >= 0:
        return 0., 0., 0.
    sx, sy, _ = elastic_stress((ex, ey, 0.), e, nu)
    if max(sx, sy) <= 0:
        return sx, sy, 0.
    return (e*ex, 0., 0.) if ex < ey else (0., e*ey, 0.)


def equal_biaxial_j2(strain, e=210000., nu=.3, fy=235., h=0.):
    """Monotonic positive biaxial strain; associated J2 gives ep_x=alpha/2."""
    c = e/(1-nu)
    trial = c*strain
    alpha = max(0., (trial-fy)/(h+c/2))
    return trial-c*alpha/2, alpha
