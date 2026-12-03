"""Task 07b-B native section driver and independent section references.

The native class is driven only through its public Kratos constitutive-law
interface. Two independent references integrate the same physical model without
calling the production section assembly:

* ``IndependentSection(route="native")`` uses one separate native
  ``PlaneStressJ2Projected5DLaw`` instance per thickness point and assembles the
  layer map, resultants and tangent in NumPy (reference A).
* ``IndependentSection(route="constrained")`` uses the independently implemented
  constrained three-dimensional backward-Euler return with a bracketed
  thickness-normal stress solve (reference B).

Both reuse the fixed parabolic profile, the composite Simpson rule and the
canonical generalized ordering established by Task 07b-A.
"""

import math

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.ConstitutiveLawsApplication  # noqa: F401
import KratosMultiphysics.StructuralMechanicsApplication  # noqa: F401
import KratosMultiphysics.ShellConstitutiveLawsApplication as SCL

from verification.five_component_reference import Constrained3D, History, tensor_to_mandel

E, NU, FY = 210000.0, 0.30, 235.0
G = E / (2.0 * (1.0 + NU))
TY = FY / math.sqrt(3.0)
THICKNESS = 2.0
POINTS = 17
SECTION_NAME = "ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw"
INNER_NAME = "PlaneStressJ2Projected5DLaw"
THREE_COMPONENT_INNER = "PlaneStressJ2ProjectedLaw"
SCALE = np.array([1.0, 1.0, 1.0, THICKNESS, THICKNESS, THICKNESS, 1.0, 1.0])
BLOCKS = dict(mm=(slice(0, 3), slice(0, 3)), mb=(slice(0, 3), slice(3, 6)),
              ms=(slice(0, 3), slice(6, 8)), bm=(slice(3, 6), slice(0, 3)),
              bb=(slice(3, 6), slice(3, 6)), bs=(slice(3, 6), slice(6, 8)),
              sm=(slice(6, 8), slice(0, 3)), sb=(slice(6, 8), slice(3, 6)),
              ss=(slice(6, 8), slice(6, 8)))

STRESS_ENERGY = KM.KratosGlobals.GetVariable("STRAIN_ENERGY")
MATERIAL_PLASTIC_TENSOR = KM.KratosGlobals.GetVariable("PLASTIC_STRAIN_TENSOR")
MATERIAL_ALPHA = KM.KratosGlobals.GetVariable("EQUIVALENT_PLASTIC_STRAIN")
MATERIAL_DISSIPATION = KM.KratosGlobals.GetVariable("PLASTIC_DISSIPATION")
LAYER_STRESS = SCL.SHELL_CL_SECTION_LAYER_STRESS
LAYER_PLASTIC = SCL.SHELL_CL_SECTION_LAYER_PLASTIC_STRAIN
LAYER_ALPHA = SCL.SHELL_CL_SECTION_LAYER_EQUIVALENT_PLASTIC_STRAIN
LAYER_DISSIPATION = SCL.SHELL_CL_SECTION_LAYER_PLASTIC_DISSIPATION
LAYER_THICKNESS = SCL.SHELL_CL_SECTION_LAYER_THICKNESS_STRAIN
SECTION_STRAIN = SCL.SHELL_CL_SECTION_STRAIN
SECTION_RESULTANT = SCL.SHELL_CL_SECTION_RESULTANT
DIRECT_SHEAR = SCL.SHELL_CL_SECTION_DIRECT_SHEAR_RESULTANT
ELASTIC_ENERGY = SCL.SHELL_CL_SECTION_ELASTIC_ENERGY
PLASTIC_DISSIPATION = SCL.SHELL_CL_SECTION_PLASTIC_DISSIPATION
MEAN_THICKNESS_STRAIN = SCL.SHELL_CL_SECTION_THICKNESS_STRAIN_MEAN
TOP_MISES = SCL.SHELL_CL_SECTION_TOP_VON_MISES_STRESS
MIDDLE_MISES = SCL.SHELL_CL_SECTION_MIDDLE_VON_MISES_STRESS
BOTTOM_MISES = SCL.SHELL_CL_SECTION_BOTTOM_VON_MISES_STRESS
LAYER_COORDINATE = SCL.SHELL_CL_SECTION_LAYER_COORDINATE
LAYER_WEIGHT = SCL.SHELL_CL_SECTION_LAYER_WEIGHT
LAYER_PROFILE = SCL.SHELL_CL_SECTION_LAYER_PROFILE
POINT_COUNT = SCL.SHELL_CL_SECTION_THICKNESS_POINTS

VECTOR_VARIABLES = (SECTION_STRAIN, SECTION_RESULTANT, DIRECT_SHEAR, LAYER_COORDINATE,
                    LAYER_WEIGHT, LAYER_PROFILE, LAYER_ALPHA, LAYER_DISSIPATION, LAYER_THICKNESS)
MATRIX_VARIABLES = (LAYER_STRESS, LAYER_PLASTIC)
SCALAR_VARIABLES = (ELASTIC_ENERGY, PLASTIC_DISSIPATION, MEAN_THICKNESS_STRAIN,
                    TOP_MISES, MIDDLE_MISES, BOTTOM_MISES)


# --------------------------------------------------------------------------- #
# Configuration helpers
# --------------------------------------------------------------------------- #

def simpson(count, thickness=THICKNESS):
    """Independent composite Simpson rule in the native top-to-bottom layout."""
    assert count >= 3 and count % 2 == 1
    xi = np.array([1.0 - 2.0 * i / (count - 1) for i in range(count)])
    step = thickness / (count - 1)
    pattern = np.ones(count)
    pattern[1:-1:2] = 4.0
    pattern[2:-1:2] = 2.0
    return xi, pattern * step / 3.0


def profile(xi):
    """Fixed parabolic transverse-shear profile with continuous normalization."""
    return 1.25 * (1.0 - np.asarray(xi) ** 2)


def layer_map(count, thickness=THICKNESS):
    xi, weights = simpson(count, thickness)
    z = 0.5 * thickness * xi
    f = profile(xi)
    B = np.zeros((count, 5, 8))
    B[:, :3, :3] = np.eye(3)
    B[:, :3, 3:6] = z[:, None, None] * np.eye(3)
    B[:, 3:, 6:] = f[:, None, None] * np.eye(2)
    return z, weights, f, B


def elastic_matrix(material=(E, NU)):
    young, nu = material
    matrix = np.eye(5) * young / (2.0 * (1.0 + nu))
    matrix[:2, :2] = young / (1.0 - nu * nu) * np.array([[1.0, nu], [nu, 1.0]])
    return matrix


def virtual_energy_stiffness(count, thickness=THICKNESS, material=(E, NU)):
    """K_s,N = G * sum(w f^2) for the sampled rule."""
    shear = material[0] / (2.0 * (1.0 + material[1]))
    _, weights, f, _ = layer_map(count, thickness)
    return shear * (weights @ (f * f))


def expected_shear_stiffness(count, thickness=THICKNESS, material=(E, NU)):
    """Analytical K_s,N = (5/6) G h [1 + 4/(N-1)^4]."""
    shear = material[0] / (2.0 * (1.0 + material[1]))
    return (5.0 / 6.0) * shear * thickness * (1.0 + 4.0 / (count - 1) ** 4)


def mises(stress):
    stress = np.asarray(stress)
    mean = 0.5 * (stress[0] + stress[1])
    deviator = 0.5 * (stress[0] - stress[1])
    return float(math.hypot(mean, math.sqrt(3.0) * math.hypot(deviator,
                                                              math.hypot(stress[2], math.hypot(stress[3], stress[4])))))


def elastic_energy_density(stress, material=(E, NU)):
    young, nu = material
    shear = young / (2.0 * (1.0 + nu))
    normal = stress[0] * (stress[0] - nu * stress[1]) + stress[1] * (stress[1] - nu * stress[0])
    return 0.5 * (normal / young + (stress[2] ** 2 + stress[3] ** 2 + stress[4] ** 2) / shear)


def scaled(matrix, thickness=THICKNESS):
    """S^-T C S^-1 for matrices, S^-T v for resultants and S^-1 for strains."""
    scale = np.array([1.0, 1.0, 1.0, thickness, thickness, thickness, 1.0, 1.0])
    values = np.asarray(matrix, dtype=float)
    if values.ndim == 1:
        return values / scale
    return values / np.outer(scale, scale)


def relative(actual, reference, floor=None):
    actual = np.asarray(actual, dtype=float)
    reference = np.asarray(reference, dtype=float)
    floor = 1e-3 * E * THICKNESS if floor is None else floor
    return float(np.linalg.norm(actual - reference) / max(np.linalg.norm(reference), floor))


def absmax(values):
    return float(np.max(np.abs(np.asarray(values))))


# --------------------------------------------------------------------------- #
# Native section
# --------------------------------------------------------------------------- #

def build_properties(model_part, thickness=THICKNESS, points=None, material=(E, NU, FY),
                     density=None, law_name=SECTION_NAME, inner_name=INNER_NAME):
    props = model_part.CreateNewProperties(1)
    props.SetValue(KM.THICKNESS, float(thickness))
    if points is not None:
        props.SetValue(POINT_COUNT, int(points))
    if density is not None:
        props.SetValue(KM.DENSITY, float(density))
    props.SetValue(KM.CONSTITUTIVE_LAW, KM.KratosGlobals.GetConstitutiveLaw(law_name).Clone())
    sub = model_part.CreateNewProperties(2)
    sub.SetValue(KM.YOUNG_MODULUS, float(material[0]))
    sub.SetValue(KM.POISSON_RATIO, float(material[1]))
    sub.SetValue(KM.YIELD_STRESS, float(material[2]))
    if density is not None:
        sub.SetValue(KM.DENSITY, float(density))
    sub.SetValue(KM.CONSTITUTIVE_LAW, KM.KratosGlobals.GetConstitutiveLaw(inner_name).Clone())
    props.AddSubProperties(sub)
    return props


def triangle(model_part, edge=1.0):
    nodes = [model_part.CreateNewNode(i, *xyz) for i, xyz in
             enumerate(((0.0, 0.0, 0.0), (edge, 0.0, 0.0), (0.0, edge, 0.0)), 1)]
    return KM.Triangle3D3(*nodes)


class NativeSection:
    """One native section instance at one surface integration point."""

    def __init__(self, thickness=THICKNESS, points=None, material=(E, NU, FY), density=None,
                 edge=1.0):
        self.model = KM.Model()
        self.mp = self.model.CreateModelPart("Section")
        self.mp.ProcessInfo.SetValue(KM.DOMAIN_SIZE, 3)
        self.thickness = float(thickness)
        self.material = tuple(float(value) for value in material)
        self.geometry = triangle(self.mp, edge)
        self.props = build_properties(self.mp, thickness, points, material, density)
        self.law = self.props.GetValue(KM.CONSTITUTIVE_LAW).Clone()
        # The modern shell elements initialize the section with empty shape
        # function values: no geometry-specific shape data is available.
        self.law.InitializeMaterial(self.props, self.geometry, KM.Vector())
        self.points = int(self.law.GetValue(POINT_COUNT))
        self._parameters()

    # -- facility ---------------------------------------------------------- #
    @classmethod
    def _from_law(cls, law, geometry, props, process_info):
        new = cls.__new__(cls)
        new.law, new.geometry, new.props = law, geometry, props
        new.thickness = float(props[KM.THICKNESS])
        new.material = (float(props.GetSubProperties()[0][KM.YOUNG_MODULUS]),
                        float(props.GetSubProperties()[0][KM.POISSON_RATIO]),
                        float(props.GetSubProperties()[0][KM.YIELD_STRESS]))
        new.points = int(law.GetValue(POINT_COUNT))
        new._parameters(process_info)
        return new

    def _parameters(self, process_info=None):
        process_info = self.mp.ProcessInfo if process_info is None else process_info
        self.process_info = process_info
        self.params = KM.ConstitutiveLawParameters(self.geometry, self.props, process_info)
        self.strain = KM.Vector(8, 0.0)
        self.stress = KM.Vector(8, 0.0)
        self.tangent = KM.Matrix(8, 8, 0.0)
        self.params.SetStrainVector(self.strain)
        self.params.SetStressVector(self.stress)
        self.params.SetConstitutiveMatrix(self.tangent)
        self.params.SetShapeFunctionsValues(KM.Vector())
        self.options = self.params.GetOptions()
        self.options.Set(KM.ConstitutiveLaw.USE_ELEMENT_PROVIDED_STRAIN, True)
        self.options.Set(KM.ConstitutiveLaw.COMPUTE_STRESS, True)
        self.options.Set(KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR, True)

    def clone(self):
        return NativeSection._from_law(self.law.Clone(), self.geometry, self.props,
                                       self.process_info)

    def set_target(self, target):
        for i, value in enumerate(target):
            self.strain[i] = float(value)

    def set_options(self, stress=True, tangent=True, provided=True):
        self.options.Set(KM.ConstitutiveLaw.USE_ELEMENT_PROVIDED_STRAIN, provided)
        self.options.Set(KM.ConstitutiveLaw.COMPUTE_STRESS, stress)
        self.options.Set(KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR, tangent)

    def response(self, target=None, stress=True, tangent=True):
        if target is not None:
            self.set_target(target)
        self.set_options(stress, tangent)
        self.law.CalculateMaterialResponseCauchy(self.params)
        return (np.array(list(self.stress)) if stress else None,
                np.array([[self.tangent[i, j] for j in range(8)] for i in range(8)])
                if tangent else None)

    def commit(self, target=None):
        if target is not None:
            self.set_target(target)
        self.law.FinalizeMaterialResponseCauchy(self.params)

    # -- diagnostics ------------------------------------------------------- #
    def value(self, variable):
        return self.law.GetValue(variable)

    def trial_value(self, variable, target):
        self.set_target(target)
        return self.law.CalculateValue(self.params, variable)

    def matrices(self, variable):
        return np.array(self.value(variable).to_numpy() if hasattr(self.value(variable), "to_numpy")
                        else self.value(variable))

    def committed(self):
        strain = np.array(list(self.value(SECTION_STRAIN)))
        resultant = np.array(list(self.value(SECTION_RESULTANT)))
        direct = np.array(list(self.value(DIRECT_SHEAR)))
        layer_stress = np.array(self.value(LAYER_STRESS))
        layer_plastic = np.array(self.value(LAYER_PLASTIC))
        alpha = np.array(list(self.value(LAYER_ALPHA)))
        dissipation = np.array(list(self.value(LAYER_DISSIPATION)))
        thickness_strain = np.array(list(self.value(LAYER_THICKNESS)))
        return dict(strain=strain, resultant=resultant, direct=direct,
                    layer_stress=layer_stress, layer_plastic=layer_plastic,
                    alpha=alpha, dissipation=dissipation,
                    thickness_strain=thickness_strain,
                    elastic_energy=float(self.value(ELASTIC_ENERGY)),
                    plastic_dissipation=float(self.value(PLASTIC_DISSIPATION)),
                    mean_thickness_strain=float(self.value(MEAN_THICKNESS_STRAIN)),
                    top_mises=float(self.value(TOP_MISES)),
                    middle_mises=float(self.value(MIDDLE_MISES)),
                    bottom_mises=float(self.value(BOTTOM_MISES)))

    def configuration(self):
        return dict(coordinates=np.array(list(self.value(LAYER_COORDINATE))),
                    weights=np.array(list(self.value(LAYER_WEIGHT))),
                    profile=np.array(list(self.value(LAYER_PROFILE))),
                    points=int(self.value(POINT_COUNT)),
                    thickness=float(self.value(KM.THICKNESS)))


class NativePoint5D:
    """One independent native five-component material point (reference A layer)."""

    def __init__(self, material=(E, NU, FY), edge=1.0):
        self.model = KM.Model()
        self.mp = self.model.CreateModelPart("Point")
        self.mp.ProcessInfo.SetValue(KM.DOMAIN_SIZE, 3)
        self.geometry = triangle(self.mp, edge)
        props = self.mp.CreateNewProperties(1)
        for variable, value in zip((KM.YOUNG_MODULUS, KM.POISSON_RATIO, KM.YIELD_STRESS),
                                   material, strict=True):
            props.SetValue(variable, float(value))
        self.props = props
        self.law = KM.KratosGlobals.GetConstitutiveLaw(INNER_NAME).Clone()
        self.law.InitializeMaterial(props, self.geometry, KM.Vector())
        self.params = KM.ConstitutiveLawParameters(self.geometry, props, self.mp.ProcessInfo)
        self.strain = KM.Vector(5, 0.0)
        self.stress = KM.Vector(5, 0.0)
        self.tangent = KM.Matrix(5, 5, 0.0)
        self.params.SetStrainVector(self.strain)
        self.params.SetStressVector(self.stress)
        self.params.SetConstitutiveMatrix(self.tangent)
        self.options = self.params.GetOptions()
        self.options.Set(KM.ConstitutiveLaw.USE_ELEMENT_PROVIDED_STRAIN, True)
        self.options.Set(KM.ConstitutiveLaw.COMPUTE_STRESS, True)
        self.options.Set(KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR, True)

    def set_target(self, strain):
        for i, value in enumerate(strain):
            self.strain[i] = float(value)

    def response(self, strain, tangent=True):
        self.set_target(strain)
        self.options.Set(KM.ConstitutiveLaw.COMPUTE_STRESS, True)
        self.options.Set(KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR, tangent)
        self.law.CalculateMaterialResponseCauchy(self.params)
        return (np.array(list(self.stress)),
                np.array([[self.tangent[i, j] for j in range(5)] for i in range(5)])
                if tangent else None)

    def trial_value(self, variable, strain):
        self.set_target(strain)
        return self.law.CalculateValue(self.params, variable)

    def commit(self, strain):
        self.set_target(strain)
        self.law.FinalizeMaterialResponseCauchy(self.params)


class IndependentSection:
    """Independent work-conjugate section integration (references A and B)."""

    def __init__(self, route="native", thickness=THICKNESS, points=POINTS,
                 material=(E, NU, FY)):
        assert route in ("native", "constrained")
        self.route = route
        self.thickness = float(thickness)
        self.points = int(points)
        self.material = tuple(float(value) for value in material)
        self.z, self.weights, self.f, self.B = layer_map(self.points, self.thickness)
        if route == "native":
            self.layers = [NativePoint5D(material) for _ in range(self.points)]
            self.history = [None] * self.points
        else:
            self.layers = [Constrained3D(*material) for _ in range(self.points)]
            self.history = [History.virgin() for _ in range(self.points)]

    def clone(self):
        new = IndependentSection.__new__(IndependentSection)
        new.route, new.thickness, new.points, new.material = (
            self.route, self.thickness, self.points, self.material)
        new.z, new.weights, new.f, new.B = self.z, self.weights, self.f, self.B
        if self.route == "native":
            # Native layer instances are cloned through their own law interface.
            new.layers = []
            for layer in self.layers:
                copy = NativePoint5D.__new__(NativePoint5D)
                copy.model, copy.mp, copy.props, copy.geometry = (
                    layer.model, layer.mp, layer.props, layer.geometry)
                copy.law = layer.law.Clone()
                copy.params = KM.ConstitutiveLawParameters(layer.geometry, layer.props,
                                                           layer.mp.ProcessInfo)
                copy.strain, copy.stress, copy.tangent = (
                    KM.Vector(5, 0.0), KM.Vector(5, 0.0), KM.Matrix(5, 5, 0.0))
                copy.params.SetStrainVector(copy.strain)
                copy.params.SetStressVector(copy.stress)
                copy.params.SetConstitutiveMatrix(copy.tangent)
                copy.options = copy.params.GetOptions()
                copy.options.Set(KM.ConstitutiveLaw.USE_ELEMENT_PROVIDED_STRAIN, True)
                new.layers.append(copy)
            new.history = [None] * self.points
        else:
            new.layers = [Constrained3D(*self.material) for _ in range(self.points)]
            new.history = list(self.history)
        return new

    def trial(self, target, tangent=True, diagnostics=True):
        stresses, tangents, states = [], [], []
        for i, strain in enumerate(self.B @ np.asarray(target, dtype=float)):
            if self.route == "native":
                stress, matrix = self.layers[i].response(strain, tangent=tangent)
                plastic = np.array(self.layers[i].trial_value(MATERIAL_PLASTIC_TENSOR, strain))
                alpha = float(self.layers[i].trial_value(MATERIAL_ALPHA, strain))
                dissipation = float(self.layers[i].trial_value(MATERIAL_DISSIPATION, strain))
                energy = float(self.layers[i].trial_value(STRESS_ENERGY, strain))
                state = dict(plastic=np.array([plastic[0, 0], plastic[1, 1], plastic[2, 2],
                                               plastic[0, 1], plastic[1, 2], plastic[0, 2]]),
                             alpha=alpha, dissipation=dissipation, energy=energy)
            else:
                solution = self.layers[i].solve(strain, self.history[i], tangent=tangent)
                stress, matrix = solution.retained_stress, solution.schur
                state = dict(plastic=np.array([solution.history.plastic[0],
                                               solution.history.plastic[1],
                                               solution.history.plastic[2],
                                               solution.history.plastic[3] / math.sqrt(2.0),
                                               solution.history.plastic[4] / math.sqrt(2.0),
                                               solution.history.plastic[5] / math.sqrt(2.0)]),
                             alpha=solution.history.alpha,
                             dissipation=solution.history.dissipation,
                             energy=solution.energy)
            stresses.append(stress)
            tangents.append(matrix)
            states.append(state)
        stress = np.array(stresses)
        resultant = np.einsum("l,lji,lj->i", self.weights, self.B, stress)
        section_tangent = (np.einsum("l,lji,ljk,lkn->in", self.weights, self.B, tangents, self.B)
                           if tangent else None)
        direct = self.weights @ stress[:, 3:]
        energy = float(self.weights @ [state["energy"] for state in states])
        dissipation = float(self.weights @ [state["dissipation"] for state in states])
        mean_thickness = float(self.weights @ [state["plastic"][2] - self.material[1] *
                                              (s[0] + s[1]) / self.material[0]
                                              for state, s in zip(states, stress)]) / self.thickness
        return dict(resultant=resultant, tangent=section_tangent, stress=stress,
                    direct=direct, energy=energy, dissipation=dissipation,
                    states=states, thickness_strain_mean=mean_thickness)

    def commit(self, target, trial=None):
        trial = self.trial(target) if trial is None else trial
        if self.route == "native":
            for layer, strain in zip(self.layers, self.B @ np.asarray(target, dtype=float)):
                layer.commit(strain)
        else:
            accepted = []
            for i, strain in enumerate(self.B @ np.asarray(target, dtype=float)):
                solution = self.layers[i].solve(strain, self.history[i])
                accepted.append(solution.history)
            self.history = accepted
        self.accepted = trial
        self.accepted_target = np.array(target, dtype=float)
        return trial

    def committed(self):
        """Committed diagnostics, read back from the independent layer state."""
        trial = getattr(self, "accepted", None)
        if trial is None:
            raise RuntimeError("IndependentSection has no accepted state")
        result = dict(trial)
        if self.route == "native":
            alpha, dissipation = [], []
            for layer in self.layers:
                alpha.append(float(layer.law.GetValue(MATERIAL_ALPHA)))
                dissipation.append(float(layer.law.GetValue(MATERIAL_DISSIPATION)))
            result["alpha"] = np.array(alpha)
            result["dissipation"] = np.array(dissipation)
            result["plastic_dissipation"] = float(self.weights @ dissipation)
        return result


def displacement(index, magnitude=1.0):
    """Unit generalized basis strain."""
    target = np.zeros(8)
    target[index] = magnitude
    return target
