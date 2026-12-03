"""Reproducible small-strain nodal targets, histories and planar geometries."""

import numpy as np

from scripts.task07bc1.operators import nodal_target


GEOMETRIES = {
    "square": [(0, 0), (20, 0), (20, 20), (0, 20)],
    "rectangle": [(0, 0), (25, 0), (25, 15), (0, 15)],
    "parallelogram": [(0, 0), (25, 0), (30, 15), (5, 15)],
    "skew": [(0, 0), (25, 0), (29, 17), (2, 13)],
    "trapezoid": [(0, 0), (25, 0), (22, 16), (4, 16)],
    "distorted": [(0, 0), (27, 0), (19, 16), (4, 11)],
    "slender": [(0, 0), (40, 0), (40, 4), (0, 4)],
}

CASES = {
    "E01": dict(ex=.00035, ey=-.0001, xy=.00015),
    "E02": dict(ex=.00042, ey=-.00007, nonaffine=.0006),
    "E03": dict(ex=.00021, kx=.00037, ky=-.00018, kxy=.0001, sx=.00032,
                sy=-.00026, nonaffine=.00018),
    "P01": dict(ex=.003, ey=-.00073),
    "P02": dict(ex=.00011, kx=.00185, ky=-.00024, kxy=.00034, nonaffine=.00011),
    "P03": dict(ex=.00118, ey=-.00026, sx=.00189, sy=.00076, nonaffine=.00092),
    "P04": dict(kx=.00182, ky=.00024, kxy=-.00042, sx=.00179, sy=.00064, nonaffine=.00022),
    "P05": dict(ex=.00173, ey=-.0001, xy=.00032, kx=.0016, ky=-.00025, kxy=.00041,
                sx=-.00081, sy=.0022, nonaffine=.00072),
    "P06": dict(ex=.00176, ey=.0017, xy=.0029, kx=.0012, ky=.00051, kxy=.0011,
                sx=.00131, sy=-.00171, nonaffine=-.00061),
    "U01": {},  # Target is a proportional reduction from the accepted P05 target.
    "SHEAR": dict(sx=.00355, sy=-.00114, nonaffine=.00022),
}


def nodes(name):
    points = np.column_stack((GEOMETRIES[name], np.zeros(4)))
    if name not in ("square", "rectangle"):
        angle = 0.27
        x, y = points[:, :2].T.copy()
        points[:, 0] = x*np.cos(angle) - y*np.sin(angle) + 2.5
        points[:, 1] = x*np.sin(angle) + y*np.cos(angle) - 1.1
    return points


def targets(ops, name):
    prefix = []
    if name == "P06":
        prefix.append(nodal_target(ops, ex=.0026, ey=-.0003, xy=.0003, kx=.0011,
                                   sx=.0005, sy=.0011, nonaffine=.0005))
    if name == "U01":
        accepted = nodal_target(ops, **CASES["P05"])
        return [0.6*accepted, accepted], 0.995*accepted
    return prefix, nodal_target(ops, **CASES[name])
