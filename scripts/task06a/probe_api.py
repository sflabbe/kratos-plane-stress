import os, hashlib, traceback
import KratosMultiphysics as KM
import KratosMultiphysics.ConstitutiveLawsApplication as CLA
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ShellConstitutiveLawsApplication as SCL

print("KRATOS_INSTALL:", os.environ.get("KRATOS_INSTALL"))
inst = os.environ["KRATOS_INSTALL"]
for name in ("libKratosShellConstitutiveLawsCore.so", "libKratosConstitutiveLawsCore.so", "libKratosCore.so"):
    p = os.path.join(inst, "libs", name)
    print("HASH", name, hashlib.sha256(open(p, "rb").read()).hexdigest())

p = KM.Properties(1)
sub = KM.Properties(11)
p.AddSubProperties(sub)
print("subprops:", p.NumberOfSubproperties())

def try_law(label, fn):
    try:
        law = fn()
        print("law OK:", label, "strain_size=", law.GetStrainSize(), "wsd=", law.WorkingSpaceDimension())
    except Exception as e:
        print("law FAIL:", label, repr(e)[:150])

try_law("ThicknessIntegratedIsotropicConstitutiveLaw", CLA.ThicknessIntegratedIsotropicConstitutiveLaw)
try_law("KirchhoffPS", lambda: CLA.HyperElasticIsotropicKirchhoffPlaneStress2DLaw())
try_law("StockJ2PS", lambda: CLA.SmallStrainIsotropicPlasticityPlaneStressVonMisesVonMises())
try_law("ElasticPSUncoupledShear", lambda: CLA.ElasticIsotropicPlaneStressUncoupledShear())
try_law("Projected", SCL.PlaneStressJ2ProjectedLaw)
try_law("Constrained", SCL.PlaneStressJ2ElastoPlasticLaw)

model = KM.Model()
mp = model.CreateModelPart("MP")
mp.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
mp.AddNodalSolutionStepVariable(KM.ROTATION)
mp.ProcessInfo[KM.DOMAIN_SIZE] = 3
props = mp.CreateNewProperties(1)
props.SetValue(KM.THICKNESS, 0.1)
for i, xyz in enumerate(((0.,0.,0.),(1.,0.,0.),(0.,1.,0.),(1.,1.,0.))), 1:
    mp.CreateNewNode(i, *xyz)
for ename in ("CSDSG3ThickShellLinearElement3D3N", "MITCThickShellElement3D4N",
              "CSDSG3ThickShellCorotationalElement3D3N", "MITCThickShellCorotationalElement3D4N"):
    try:
        nodes = [1,2,3] if "3D3N" in ename else [1,2,4,3]
        el = mp.CreateNewElement(ename, 1, nodes, props)
        print("element OK:", ename, type(el).__name__)
    except Exception as e:
        print("element FAIL:", ename, repr(e)[:200])
