"""Task 06a — native modern-shell section harness.

Builds the actual upstream ThicknessIntegratedIsotropicConstitutiveLaw wrapper
around each inner plane-stress law, drives it through its native public
interface (InitializeMaterial / CalculateMaterialResponseCauchy /
InitializeMaterialResponseCauchy / FinalizeMaterialResponseCauchy), and
provides an independent through-thickness reference that maintains its own
per-layer constitutive history (modal backward Euler for the projected and
constrained laws, independent native instances for the stock law).

Run inside Debian WSL2 with scripts/task06a/wsl_env.sh sourced.
"""
import math
import os
import hashlib

import KratosMultiphysics as KM
import KratosMultiphysics.ConstitutiveLawsApplication as CLA
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ShellConstitutiveLawsApplication as SCL

from verification.scientific_reference import modal_be_step, ps_elastic

E, NU, FY, H = 210000.0, 0.30, 235.0, 0.0

# Configuration id -> (registered inner law name, kind)
INNER_LAWS = {
    "E": ("KirchhoffSaintVenantPlaneStress2DLaw", "elastic"),
    "P": ("PlaneStressJ2ProjectedLaw", "projected"),
    "C": ("PlaneStressJ2ElastoPlasticLaw", "constrained"),
    "S": ("SmallStrainIsotropicPlasticityPlaneStressVonMisesVonMises", "stock"),
}

G_MOD = E / (2.0 * (1.0 + NU))
D_PLANE = E / (1.0 - NU * NU)


def env_record():
    inst = os.environ.get("KRATOS_INSTALL", "")
    libs = {}
    for name in ("libKratosCore.so", "libKratosConstitutiveLawsCore.so",
                 "libKratosShellConstitutiveLawsCore.so",
                 "libKratosStructuralMechanicsCore.so"):
        p = os.path.join(inst, "libs", name)
        libs[name] = hashlib.sha256(open(p, "rb").read()).hexdigest() if os.path.exists(p) else None
    import platform
    return {
        "kratos_pin": "96bad120e292818e24589cb5edc5a1237c89c550",
        "kratos_install": inst,
        "python": platform.python_version(),
        "platform": platform.platform(),
        "omp_num_threads": os.environ.get("OMP_NUM_THREADS"),
        "lib_sha256": libs,
    }


def quadrature(n_points, thickness):
    """Replicates ThicknessIntegratedIsotropicConstitutiveLaw::
    CalculateCoordinatesAndWeights: composite Simpson weights normalized to
    sum 1, coordinates from +h/2 (top, layer 0) to -h/2 (bottom), physical
    weight = normalized weight * thickness."""
    coords = []
    z = 0.5 * thickness
    dz = thickness / (n_points - 1) if n_points > 1 else 0.0
    for i in range(n_points):
        coords.append(z)
        z -= dz
    if n_points >= 3:
        sw = [1.0] * n_points
        for i in range(1, n_points - 1):
            sw[i] = 2.0 if i % 2 == 0 else 4.0
        tot = sum(sw)
        w = [s / tot * thickness for s in sw]
    else:
        w = [thickness / n_points] * n_points
    return coords, w


def stenberg_factor(thickness, h_max):
    """Wrapper shear stabilization: (5/6) t^2 / (t^2 + 0.1 h_max^2)."""
    t2 = thickness * thickness
    return (5.0 / 6.0) * t2 / (t2 + 0.1 * h_max * h_max)


def _inner_properties(mp, inner_name):
    props = mp.CreateNewProperties(2)
    props.SetValue(KM.YOUNG_MODULUS, E)
    props.SetValue(KM.POISSON_RATIO, NU)
    props.SetValue(KM.DENSITY, 0.0)
    props.SetValue(KM.YIELD_STRESS, FY)
    if inner_name == "PlaneStressJ2ElastoPlasticLaw":
        props.SetValue(SCL.SHELL_CL_ISOTROPIC_HARDENING_MODULUS, H)
    if inner_name == "SmallStrainIsotropicPlasticityPlaneStressVonMisesVonMises":
        props.SetValue(CLA.HARDENING_CURVE, 3)
        props.SetValue(KM.FRACTURE_ENERGY, 1000.0)
    props.SetValue(KM.CONSTITUTIVE_LAW, KM.KratosGlobals.GetConstitutiveLaw(inner_name).Clone())
    return props


class SectionNative:
    """One native wrapper instance (one section, one surface point)."""

    def __init__(self, inner_name, thickness=2.0, n_points=5, edge=1.0):
        self.inner_name = inner_name
        self.thickness = thickness
        self.n_points = n_points
        self.model = KM.Model()
        self.mp = self.model.CreateModelPart("Sec")
        self.mp.ProcessInfo.SetValue(KM.DOMAIN_SIZE, 3)
        self.mp.ProcessInfo.SetValue(KM.STEP, 1)
        a = edge
        nodes = [self.mp.CreateNewNode(i, *xyz) for i, xyz in
                 enumerate(((0., 0., 0.), (a, 0., 0.), (0., a, 0.)), 1)]
        self.geometry = KM.Triangle3D3(*nodes)
        self.h_max = math.sqrt(2.0) * a
        props = self.mp.CreateNewProperties(1)
        props.SetValue(KM.THICKNESS, thickness)
        props.SetValue(KM.DENSITY, 0.0)
        outer = CLA.ThicknessIntegratedIsotropicConstitutiveLaw().Create(
            KM.Parameters('{"thickness_integration_points": %d}' % n_points))
        props.SetValue(KM.CONSTITUTIVE_LAW, outer)
        props.AddSubProperties(_inner_properties(self.mp, inner_name))
        self.props = props
        self.law = props.GetValue(KM.CONSTITUTIVE_LAW).Clone()
        shape = KM.Vector(3, 1.0 / 3.0)
        self.law.InitializeMaterial(props, self.geometry, shape)
        if self.law.Check(props, self.geometry, self.mp.ProcessInfo) != 0:
            raise RuntimeError("wrapper Check failed for " + inner_name)
        self.params = KM.ConstitutiveLawParameters(self.geometry, props, self.mp.ProcessInfo)
        self.strain = KM.Vector(8)
        self.stress = KM.Vector(8)
        self.tangent = KM.Matrix(8, 8)
        self.params.SetStrainVector(self.strain)
        self.params.SetStressVector(self.stress)
        self.params.SetConstitutiveMatrix(self.tangent)
        self.params.SetShapeFunctionsValues(shape)
        opts = KM.Flags()
        for f in (KM.ConstitutiveLaw.USE_ELEMENT_PROVIDED_STRAIN,
                  KM.ConstitutiveLaw.COMPUTE_STRESS,
                  KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR):
            opts.Set(f, True)
        self.params.SetOptions(opts)

    def set_strain(self, gen8):
        for i, v in enumerate(gen8):
            self.strain[i] = float(v)

    def response(self, gen8=None, compute_tangent=True):
        """Trial response (no history commit). Returns (stress8, tangent8)."""
        if gen8 is not None:
            self.set_strain(gen8)
        opts = self.params.GetOptions()
        opts.Set(KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR, compute_tangent)
        self.law.CalculateMaterialResponseCauchy(self.params)
        s = tuple(float(self.stress[i]) for i in range(8))
        t = tuple(tuple(float(self.tangent[i, j]) for j in range(8)) for i in range(8)) if compute_tangent else None
        return s, t

    def init_step(self, gen8=None, step=1):
        self.mp.ProcessInfo.SetValue(KM.STEP, step)
        if gen8 is not None:
            self.set_strain(gen8)
        self.law.InitializeMaterialResponseCauchy(self.params)

    def commit(self, gen8=None):
        if gen8 is not None:
            self.set_strain(gen8)
        self.law.FinalizeMaterialResponseCauchy(self.params)

    def clone(self):
        new = SectionNative.__new__(SectionNative)
        new.inner_name = self.inner_name
        new.thickness = self.thickness
        new.n_points = self.n_points
        new.model = self.model
        new.mp = self.mp
        new.geometry = self.geometry
        new.h_max = self.h_max
        new.props = self.props
        new.law = self.law.Clone()
        shape = KM.Vector(3, 1.0 / 3.0)
        new.law.InitializeMaterial(self.props, self.geometry, shape)
        new.params = KM.ConstitutiveLawParameters(self.geometry, self.props, self.mp.ProcessInfo)
        new.strain = KM.Vector(8)
        new.stress = KM.Vector(8)
        new.tangent = KM.Matrix(8, 8)
        new.params.SetStrainVector(new.strain)
        new.params.SetStressVector(new.stress)
        new.params.SetConstitutiveMatrix(new.tangent)
        new.params.SetShapeFunctionsValues(shape)
        opts = KM.Flags()
        for f in (KM.ConstitutiveLaw.USE_ELEMENT_PROVIDED_STRAIN,
                  KM.ConstitutiveLaw.COMPUTE_STRESS,
                  KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR):
            opts.Set(f, True)
        new.params.SetOptions(opts)
        return new

    def layer_output(self, variable):
        """GetValue on the wrapper for a per-layer surface variable."""
        out = self.law.GetValue(variable)
        return tuple(float(out[i]) for i in range(out.Size()))

    def calculate_value_double(self, variable, gen8):
        self.set_strain(gen8)
        try:
            return float(self.law.CalculateValue(self.params, variable))
        except TypeError:
            return float(self.law.CalculateValue(self.params, variable, 0.0))


class NativeLayerPoint:
    """One independent native inner-law instance (reference material point)."""

    def __init__(self, inner_name):
        self.model = KM.Model()
        self.mp = self.model.CreateModelPart("Pt")
        self.mp.ProcessInfo.SetValue(KM.DOMAIN_SIZE, 2)
        self.mp.ProcessInfo.SetValue(KM.STEP, 1)
        nodes = [self.mp.CreateNewNode(i, *xyz) for i, xyz in
                 enumerate(((0., 0., 0.), (1., 0., 0.), (0., 1., 0.)), 1)]
        self.geometry = KM.Triangle2D3(*nodes)
        self.props = _inner_properties(self.mp, inner_name)
        self.law = self.props.GetValue(KM.CONSTITUTIVE_LAW).Clone()
        shape = KM.Vector(3, 1.0 / 3.0)
        self.law.InitializeMaterial(self.props, self.geometry, shape)
        self.params = KM.ConstitutiveLawParameters(self.geometry, self.props, self.mp.ProcessInfo)
        self.strain = KM.Vector(3)
        self.stress = KM.Vector(3)
        self.tangent = KM.Matrix(3, 3)
        self.params.SetStrainVector(self.strain)
        self.params.SetStressVector(self.stress)
        self.params.SetConstitutiveMatrix(self.tangent)
        self.params.SetShapeFunctionsValues(shape)
        opts = KM.Flags()
        for f in (KM.ConstitutiveLaw.USE_ELEMENT_PROVIDED_STRAIN,
                  KM.ConstitutiveLaw.COMPUTE_STRESS,
                  KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR):
            opts.Set(f, True)
        self.params.SetOptions(opts)

    def response(self, strain3, tangent=False):
        for i, v in enumerate(strain3):
            self.strain[i] = float(v)
        # mirror the wrapper: F = I + sym(eps) (equivalent small-deformation
        # gradient), detF; needed by finite-strain inner laws (e.g. Kirchhoff)
        ex, ey, g = strain3
        F = KM.Matrix(2, 2)
        F[0, 0] = 1.0 + ex
        F[0, 1] = 0.5 * g
        F[1, 0] = 0.5 * g
        F[1, 1] = 1.0 + ey
        self.params.SetDeformationGradientF(F)
        self.params.SetDeterminantF(F[0, 0] * F[1, 1] - F[0, 1] * F[1, 0])
        self.params.GetOptions().Set(KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR, tangent)
        self.law.CalculateMaterialResponseCauchy(self.params)
        s = tuple(float(self.stress[i]) for i in range(3))
        t = tuple(tuple(float(self.tangent[i, j]) for j in range(3)) for i in range(3)) if tangent else None
        return s, t

    def init_step(self, strain3, step=1):
        self.mp.ProcessInfo.SetValue(KM.STEP, step)
        for i, v in enumerate(strain3):
            self.strain[i] = float(v)
        self.law.InitializeMaterialResponseCauchy(self.params)

    def commit(self, strain3=None):
        if strain3 is not None:
            for i, v in enumerate(strain3):
                self.strain[i] = float(v)
        self.law.FinalizeMaterialResponseCauchy(self.params)


class ModalLayer:
    """Pure-Python modal backward-Euler material point (qualified reference)."""

    def __init__(self):
        self.stress = (0.0, 0.0, 0.0)
        self.prev = (0.0, 0.0, 0.0)

    def response(self, strain3, tangent=False):
        step = modal_be_step(self.stress, self.prev, strain3, E, NU, FY)
        return step["stress"], step

    def commit(self, strain3):
        step = modal_be_step(self.stress, self.prev, strain3, E, NU, FY)
        self.prev = tuple(strain3)
        self.stress = step["stress"]


class RefSection:
    """Independent through-thickness integration over the documented discrete
    quadrature, with independently maintained per-layer histories.

    kind: 'modal' (modal BE), 'native' (independent native inner laws),
    'elastic' (analytical linear elastic)."""

    def __init__(self, kind, thickness=2.0, n_points=5, h_max=math.sqrt(2.0), inner_name=None):
        self.kind = kind
        self.thickness = thickness
        self.n_points = n_points
        self.h_max = h_max
        self.coords, self.weights = quadrature(n_points, thickness)
        self.stenberg = stenberg_factor(thickness, h_max)
        if kind == "modal":
            self.layers = [ModalLayer() for _ in range(n_points)]
        elif kind == "native":
            self.layers = [NativeLayerPoint(inner_name) for _ in range(n_points)]
        elif kind == "elastic":
            self.layers = None
        else:
            raise ValueError(kind)

    def layer_strain(self, gen8, z):
        return (gen8[0] + z * gen8[3], gen8[1] + z * gen8[4], gen8[2] + z * gen8[5])

    def trial(self, gen8):
        """Section resultants from committed state without committing."""
        res = [0.0] * 8
        per_layer = []
        for z, w, layer in zip(self.coords, self.weights, self.layers or [None] * self.n_points):
            eps = self.layer_strain(gen8, z)
            if self.kind == "elastic":
                sig = ps_elastic(eps, E, NU)
            else:
                sig, _ = layer.response(eps)
            per_layer.append((z, sig))
            for i in range(3):
                res[i] += w * sig[i]
                res[3 + i] += w * z * sig[i]
        res[6] = self.stenberg * G_MOD * gen8[6] * sum(self.weights)
        res[7] = self.stenberg * G_MOD * gen8[7] * sum(self.weights)
        return tuple(res), per_layer

    def commit(self, gen8, step=1):
        res = [0.0] * 8
        per_layer = []
        for z, w, layer in zip(self.coords, self.weights, self.layers or [None] * self.n_points):
            eps = self.layer_strain(gen8, z)
            if self.kind == "elastic":
                sig = ps_elastic(eps, E, NU)
            else:
                if self.kind == "native":
                    layer.init_step(eps, step)
                    sig, _ = layer.response(eps)
                    layer.commit(eps)
                else:
                    layer.commit(eps)
                    sig = layer.stress
            per_layer.append((z, sig))
            for i in range(3):
                res[i] += w * sig[i]
                res[3 + i] += w * z * sig[i]
        res[6] = self.stenberg * G_MOD * gen8[6] * sum(self.weights)
        res[7] = self.stenberg * G_MOD * gen8[7] * sum(self.weights)
        return tuple(res), per_layer


def elastic_section_matrix(thickness, h_max):
    """Analytical 8x8 elastic section tangent: A=hD, B=0, Db=h^3/12 D,
    shear diag = stenberg*G*h."""
    h = thickness
    D = [[D_PLANE, D_PLANE * NU, 0.0],
         [D_PLANE * NU, D_PLANE, 0.0],
         [0.0, 0.0, D_PLANE * (1.0 - NU) / 2.0]]
    C = [[0.0] * 8 for _ in range(8)]
    for i in range(3):
        for j in range(3):
            C[i][j] = h * D[i][j]
            C[3 + i][3 + j] = h ** 3 / 12.0 * D[i][j]
            C[i][3 + j] = 0.0
            C[3 + i][j] = 0.0
    s = stenberg_factor(h, h_max)
    C[6][6] = s * G_MOD * h
    C[7][7] = s * G_MOD * h
    return C
