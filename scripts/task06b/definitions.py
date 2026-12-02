"""Task 06b geometry, loading paths and predeclared acceptance scales."""
from math import sqrt

E, NU, FY = 210000.0, 0.3, 235.0
EY = FY / E
DP = E / (1 - NU**2)
G = E / (2 * (1 + NU))
CASES = {
    "M01F": (40., 20., 2., "Elastic axial traction with traction-free transverse edges"),
    "M01": (40., 20., 2., "Imposed axial extension, free Poisson contraction, unload and reload"),
    "M01S": (40., 20., 2., "Imposed axial extension and complementary shear tractions"),
    "B01": (40., 10., 2., "Cylindrical cantilever with edge rotation control"),
    "B02": (40., 10., 2., "Cylindrical cantilever with axial force and edge rotation control"),
    "P01": (60., 60., 2., "Simply supported square under transverse sinusoidal pressure"),
    "CRB": (160., 10., 2., "Cylindrical cantilever under end moment with free tip rotation"),
}
BASE_MESH = {"M01F": (4, 2), "M01": (1, 2), "M01S": (1, 2),
             "B01": (4, 1), "B02": (4, 1), "P01": (8, 8), "CRB": (16, 1)}
BASE_SUBDIVISIONS = {case: 16 if case == "B01" else 8 for case in CASES}
LAWS = {
    "E": "LinearElasticPlaneStress2DLaw",
    "P": "PlaneStressJ2ProjectedLaw",
    "C": "PlaneStressJ2ElastoPlasticLaw",
    "S": "SmallStrainIsotropicPlasticityPlaneStressVonMisesVonMises",
}
ELEMENTS = {
    ("CSDSG3", False): "CSDSG3ThickShellLinearElement3D3N",
    ("CSDSG3", True): "CSDSG3ThickShellCorotationalElement3D3N",
    ("MITC4", False): "MITCThickShellElement3D4N",
    ("MITC4", True): "MITCThickShellCorotationalElement3D4N",
}
EQ_REL = 1e-8
EQ_ABS = 1e-8
METRICS = {
    "material_stress_MPa": {"P": 0.0001, "C": 0.005},
    "smooth_tangent_relative": 1e-6,
    "equilibrium_force_over_Fy": 2e-6,
    "equilibrium_moment_over_Fy_L": 2e-6,
    "m01_force_over_Fy": 2e-4,
    "m01_displacement_over_yield_extension": 2e-4,
    "bending_moment_over_My": 3e-3,
    "bending_curvature_over_ky": 3e-3,
    "bending_axial_displacement_over_yield_extension": 3e-3,
    "p01_fine_elastic_Kirchhoff_relative": 0.15,
    "p01_projected_constrained_center_mm_over_h": 2e-4,
    "p01_projected_constrained_reaction_over_Fy": 2e-5,
    "corotational_small_moment_rotation_relative": 0.03,
    "active_alpha": 1e-10,
    "solver_relative_residual": EQ_REL,
    "solver_absolute_residual_per_free_dof": EQ_ABS,
}


def scales(case):
    length, width, thickness, _ = CASES[case]
    ky = 2 * FY / (thickness * DP * sqrt(1 - NU + NU**2))
    my = width * DP * thickness**3 / 12 * ky
    return length, width, thickness, ky, my


def vertices(case):
    # Commands are (axial force N, edge extension mm, shear stress MPa,
    # edge rotation rad, end moment N mm, transverse pressure amplitude MPa).
    length, width, h, ky, my = scales(case)
    fy, uy = FY * width * h, EY * length
    ry = ky * length
    pressure = 2 * FY * h**2 * 3.141592653589793**2 / (3 * (1 + NU) * length**2)
    zero = (0.,) * 6
    paths = {
        "M01F": [(0.65 * fy, 0., 0., 0., 0., 0.)],
        "M01": [(0., u * uy, 0., 0., 0., 0.) for u in (.95, 2.8, 1.8, 3.2)],
        "M01S": [(0., u * uy, s * FY, 0., 0., 0.)
                 for u, s in ((.6, 0.), (1.7, .23), (2.1, -.28), (1.4, -.1))],
        "B01": [(0., 0., 0., a * ry, 0., 0.) for a in (1., 1.75, 2.4, .77, 2.55)],
        "B02": [(a * fy, 0., 0., b * ry, 0., 0.)
                for a, b in ((.15, .55), (.20, 1.75), (.12, 1.05), (-.12, -1.1))],
        "P01": [(0., 0., 0., 0., 0., a * pressure) for a in (.4, 1.05, 1.22, 0., .6)],
        "CRB": [(0., 0., 0., 0., a * my, 0.) for a in (.1, .65, 1.2, 0.)],
    }
    return [zero, *paths[case]]


def path(case, subdivisions):
    """Every segment has the requested subdivisions and a safely elastic start."""
    points = vertices(case)
    output = []
    for segment, (start, end) in enumerate(zip(points, points[1:]), 1):
        for i in range(1, subdivisions + 1):
            output.append(dict(segment=segment, endpoint=i == subdivisions,
                               commands=[a + (b - a) * i / subdivisions
                                         for a, b in zip(start, end)]))
    return output
