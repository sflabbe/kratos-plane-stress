import os, hashlib
import KratosMultiphysics as KM
import KratosMultiphysics.ConstitutiveLawsApplication as CLA
import KratosMultiphysics.ShellConstitutiveLawsApplication as SCL

print("KRATOS_INSTALL:", os.environ.get("KRATOS_INSTALL"))
inst = os.environ["KRATOS_INSTALL"]
for name in ("libKratosShellConstitutiveLawsCore.so",):
    p = os.path.join(inst, "libs", name)
    print("HASH", name, hashlib.sha256(open(p, "rb").read()).hexdigest())

E, NU, FY, H = 210000.0, 0.3, 235.0, 0.0
THICK = 2.0

def make_wrapper(inner_name, n_points=None):
    model = KM.Model()
    mp = model.CreateModelPart("Sec")
    mp.ProcessInfo.SetValue(KM.DOMAIN_SIZE, 3)
    mp.ProcessInfo.SetValue(KM.STEP, 1)
    nodes = [mp.CreateNewNode(i, *xyz) for i, xyz in enumerate(((0.,0.,0.),(1.,0.,0.),(0.,1.,0.)), 1)]
    geometry = KM.Triangle3D3(*nodes)
    props = mp.CreateNewProperties(1)
    props.SetValue(KM.THICKNESS, THICK)
    props.SetValue(KM.DENSITY, 0.0)
    if n_points:
        outer = CLA.ThicknessIntegratedIsotropicConstitutiveLaw().Create(
            KM.Parameters('{"thickness_integration_points": %d}' % n_points))
    else:
        outer = CLA.ThicknessIntegratedIsotropicConstitutiveLaw()
    props.SetValue(KM.CONSTITUTIVE_LAW, outer)
    inner = mp.CreateNewProperties(2)
    inner.SetValue(KM.YOUNG_MODULUS, E)
    inner.SetValue(KM.POISSON_RATIO, NU)
    inner.SetValue(KM.DENSITY, 0.0)
    inner.SetValue(KM.YIELD_STRESS, FY)
    if inner_name == "PlaneStressJ2ElastoPlasticLaw":
        inner.SetValue(SCL.SHELL_CL_ISOTROPIC_HARDENING_MODULUS, H)
    if inner_name == "SmallStrainIsotropicPlasticityPlaneStressVonMisesVonMises":
        inner.SetValue(KM.HARDENING_CURVE, 3)
        inner.SetValue(KM.FRACTURE_ENERGY, 1000.0)
    inner.SetValue(KM.CONSTITUTIVE_LAW, KM.KratosGlobals.GetConstitutiveLaw(inner_name).Clone())
    props.AddSubProperties(inner)
    law = props.GetValue(KM.CONSTITUTIVE_LAW).Clone()
    shape = KM.Vector(3, 1.0/3.0)
    law.InitializeMaterial(props, geometry, shape)
    r = law.Check(props, geometry, mp.ProcessInfo)
    print("check:", r, "strain_size:", law.GetStrainSize())
    params = KM.ConstitutiveLawParameters(geometry, props, mp.ProcessInfo)
    strain = KM.Vector(8); stress = KM.Vector(8); tangent = KM.Matrix(8, 8)
    params.SetStrainVector(strain); params.SetStressVector(stress); params.SetConstitutiveMatrix(tangent)
    params.SetShapeFunctionsValues(shape)
    opts = KM.Flags()
    for f in (KM.ConstitutiveLaw.USE_ELEMENT_PROVIDED_STRAIN, KM.ConstitutiveLaw.COMPUTE_STRESS, KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR):
        opts.Set(f, True)
    params.SetOptions(opts)
    return model, mp, geometry, props, law, params, strain, stress, tangent

def show(label, gen):
    model, mp, geometry, props, law, params, strain, stress, tangent = make_wrapper("KirchhoffSaintVenantPlaneStress2DLaw", 5)
    for i, v in enumerate(gen):
        strain[i] = v
    law.CalculateMaterialResponseCauchy(params)
    print(label)
    print("  stress:", [round(float(stress[i]), 6) for i in range(8)])
    print("  tangent row0:", [round(float(tangent[0, j]), 4) for j in range(8)])
    print("  tangent diag:", [round(float(tangent[i, i]), 4) for i in range(8)])

show("pure membrane ex=1e-3", (1e-3, 0, 0, 0, 0, 0, 0, 0))
show("pure bending kxx=1e-3", (0, 0, 0, 1e-3, 0, 0, 0, 0))
show("shear gam_yz=1e-3", (0, 0, 0, 0, 0, 0, 1e-3, 0))
