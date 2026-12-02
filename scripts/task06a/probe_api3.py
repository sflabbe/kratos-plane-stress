import os, traceback
import KratosMultiphysics as KM
import KratosMultiphysics.ConstitutiveLawsApplication as CLA
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ShellConstitutiveLawsApplication as SCL

model0 = KM.Model()
for name in ("KirchhoffSaintVenantPlaneStress2DLaw",
             "ElasticPlaneStressUncoupledShear2DLaw",
             "SmallStrainIsotropicPlasticityPlaneStressVonMisesVonMises",
             "ThicknessIntegratedIsotropicConstitutiveLaw",
             "PlaneStressJ2ProjectedLaw",
             "PlaneStressJ2ElastoPlasticLaw"):
    try:
        law = KM.Factory(model0, KM.Parameters('{"name": "%s"}' % name)).Create()
        print("factory law OK:", name, "strain_size=", law.GetStrainSize(), "wsd=", law.WorkingSpaceDimension())
    except Exception as e:
        print("factory law FAIL:", name, repr(e)[:160])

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
        traceback.print_exc(limit=6)
