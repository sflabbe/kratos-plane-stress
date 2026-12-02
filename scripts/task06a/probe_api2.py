import os, traceback
import KratosMultiphysics as KM
import KratosMultiphysics.ConstitutiveLawsApplication as CLA
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ShellConstitutiveLawsApplication as SCL

print("CLA classes with PlaneStress/Kirchhoff/Elastic:")
print([c for c in dir(CLA) if ("PlaneStress" in c or "Kirchhoff" in c or "Elastic" in c)])

def try_law(label, clsname):
    try:
        cls = getattr(CLA, clsname)
        law = cls()
        print("law OK:", label, clsname, "strain_size=", law.GetStrainSize(), "wsd=", law.WorkingSpaceDimension())
        return law
    except Exception as e:
        print("law FAIL:", label, clsname, repr(e)[:120])

for clsname in ("HyperElasticIsotropicKirchhoffPlaneStress2DLaw",
                "KirchhoffPlaneStress2DLaw",
                "ElasticPlaneStress2DLaw",
                "LinearElasticPlaneStress2DLaw",
                "ElasticIsotropicPlaneStressUncoupledShear2DLaw"):
    try_law(clsname, clsname)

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
    nodes = [1,2,3] if "3D3N" in ename else [1,2,4,3]
    try:
        el = mp.CreateNewElement(ename, 1, nodes, props)
        print("element OK:", ename, type(el).__name__)
    except Exception:
        print("element FAIL:", ename)
        traceback.print_exc(limit=3)
