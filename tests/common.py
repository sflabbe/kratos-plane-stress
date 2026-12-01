"""Minimal Kratos adapter. All examples use N, mm and MPa."""
import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ConstitutiveLawsApplication as CLA
import KratosMultiphysics.ShellConstitutiveLawsApplication as SCL

E, NU, FY = 210_000.0, 0.30, 235.0
LAW_NAMES = ("j2", "projected", "no-tension")


def set_material(props, name, hardening=0.0):
    laws = {"j2": SCL.PlaneStressJ2ElastoPlasticLaw,
            "projected": SCL.PlaneStressJ2ProjectedLaw,
            "no-tension": SCL.NormalElasticNoTensionPlaneStressLaw}
    if name != "j2" and hardening != 0.0:
        raise ValueError("Only j2 supports isotropic hardening")
    props.SetValue(KM.YOUNG_MODULUS, E)
    props.SetValue(KM.POISSON_RATIO, NU)
    props.SetValue(KM.DENSITY, 0.0)  # static examples, no body force
    if name != "no-tension":
        props.SetValue(KM.YIELD_STRESS, FY)
    if name == "j2":
        props.SetValue(SCL.SHELL_CL_ISOTROPIC_HARDENING_MODULUS, hardening)
    props.SetValue(KM.CONSTITUTIVE_LAW, laws[name]())


class MaterialPoint:
    """One native law clone; calculate is trial-only, finalize commits history."""
    def __init__(self, name, hardening=0.0):
        self.name = name
        self.model = KM.Model()
        self.mp = self.model.CreateModelPart("MaterialPoint")
        self.mp.ProcessInfo.SetValue(KM.DOMAIN_SIZE, 3)
        self.mp.ProcessInfo.SetValue(KM.STEP, 1)
        self.props = self.mp.CreateNewProperties(1)
        set_material(self.props, name, hardening)
        self.props.SetValue(KM.THICKNESS, 1.0)
        for i, xyz in enumerate(((0., 0., 0.), (1., 0., 0.), (0., 1., 0.)), 1):
            self.mp.CreateNewNode(i, *xyz)
        self.element = self.mp.CreateNewElement("ShellThinElement3D3N", 1, [1, 2, 3], self.props)
        self.geometry = self.element.GetGeometry()
        self.shape = KM.Vector(3)
        for i in range(3):
            self.shape[i] = 1.0 / 3.0
        self.law = self.props.GetValue(KM.CONSTITUTIVE_LAW).Clone()
        self.law.InitializeMaterial(self.props, self.geometry, self.shape)
        self.law.Check(self.props, self.geometry, self.mp.ProcessInfo)
        self.parameters = KM.ConstitutiveLawParameters(self.geometry, self.props, self.mp.ProcessInfo)
        self.strain, self.stress, self.tangent = KM.Vector(3), KM.Vector(3), KM.Matrix(3, 3)
        self.parameters.SetStrainVector(self.strain)
        self.parameters.SetStressVector(self.stress)
        self.parameters.SetConstitutiveMatrix(self.tangent)
        self.parameters.SetShapeFunctionsValues(self.shape)
        options = KM.Flags()
        for flag in (KM.ConstitutiveLaw.USE_ELEMENT_PROVIDED_STRAIN,
                     KM.ConstitutiveLaw.COMPUTE_STRESS,
                     KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR):
            options.Set(flag, True)
        self.parameters.SetOptions(options)

    def evaluate(self, strain, commit=False):
        for i, value in enumerate(strain):
            self.strain[i] = float(value)
        self.law.CalculateMaterialResponsePK2(self.parameters)
        stress = tuple(float(self.stress[i]) for i in range(3))
        tangent = tuple(tuple(float(self.tangent[i, j]) for j in range(3)) for i in range(3))
        if commit and self.name != "no-tension":
            self.law.FinalizeMaterialResponsePK2(self.parameters)
        return stress, tangent
