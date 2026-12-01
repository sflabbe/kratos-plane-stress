"""Debug scenario 8: tangent-only vs combined flag responses."""
import KratosMultiphysics as KM
from tests.common import MaterialPoint

target = (0.002, 0.0, 0.0)


def flagged(flags):
    p = MaterialPoint("projected")
    options = KM.Flags()
    for flag in (KM.ConstitutiveLaw.USE_ELEMENT_PROVIDED_STRAIN,
                 KM.ConstitutiveLaw.COMPUTE_STRESS,
                 KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR):
        options.Set(flag, flag in flags)
    p.parameters.SetOptions(options)
    p.evaluate(target)
    return p


STRESS = {KM.ConstitutiveLaw.USE_ELEMENT_PROVIDED_STRAIN, KM.ConstitutiveLaw.COMPUTE_STRESS}
TENSOR = {KM.ConstitutiveLaw.USE_ELEMENT_PROVIDED_STRAIN, KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR}
BOTH = STRESS | {KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR}
pt = flagged(TENSOR)
pb = flagged(BOTH)
tt = tuple(tuple(pt.tangent[i, j] for j in range(3)) for i in range(3))
tb = tuple(tuple(pb.tangent[i, j] for j in range(3)) for i in range(3))
print("tensor-only tangent:")
for row in tt:
    print([f"{v:.12g}" for v in row])
print("both tangent:")
for row in tb:
    print([f"{v:.12g}" for v in row])
print("max diff", max(abs(tt[i][j] - tb[i][j]) for i in range(3) for j in range(3)))
print("tensor-only stress vector:", tuple(pt.stress[i] for i in range(3)))
