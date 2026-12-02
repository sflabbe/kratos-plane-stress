import sys, os
sys.path.insert(0, os.environ["REPO"])
sys.path.insert(0, os.path.join(os.environ["REPO"], "scripts", "task06a"))
import KratosMultiphysics as KM
import KratosMultiphysics.ConstitutiveLawsApplication as CLA
from kratos_section import SectionNative, INNER_LAWS

sec = SectionNative(INNER_LAWS["P"][0], 2.0, 5)
gen8 = (0.004, 0.002, 0.0, 0.004, 0, 0, 0, 0)
sec.init_step(gen8, 1)
sec.response(gen8, compute_tangent=False)
sec.commit(gen8)

for varname in ("PLASTIC_STRAIN_VECTOR_TOP_SURFACE", "PLASTIC_STRAIN_VECTOR_BOTTOM_SURFACE",
                "PLASTIC_STRAIN_VECTOR_MIDDLE_SURFACE", "PLASTIC_STRAIN_VECTOR"):
    var = getattr(CLA, varname)
    print(varname, "Has:", sec.law.Has(var))
    try:
        v = sec.law.GetValue(var)
        print("  GetValue(var) ->", [float(x) for x in v])
        continue
    except Exception as e:
        print("  GetValue(var) FAIL:", repr(e)[:100])
    try:
        v = KM.Vector(3)
        r = sec.law.GetValue(var, v)
        print("  GetValue(var, vec) ->", r, [float(x) for x in v])
    except Exception as e:
        print("  GetValue(var, vec) FAIL:", repr(e)[:100])

for varname in ("VON_MISES_STRESS_TOP_SURFACE", "VON_MISES_STRESS_BOTTOM_SURFACE", "VON_MISES_STRESS"):
    var = getattr(CLA, varname)
    try:
        val = sec.law.CalculateValue(sec.params, var, 0.0)
        print(varname, "CalculateValue ->", float(val))
    except Exception as e:
        print(varname, "FAIL:", repr(e)[:120])
# also try GetValue double for vm
for varname in ("VON_MISES_STRESS_TOP_SURFACE",):
    var = getattr(CLA, varname)
    try:
        print(varname, "GetValue ->", float(sec.law.GetValue(var, 0.0)))
    except Exception as e:
        print(varname, "GetValue FAIL:", repr(e)[:120])
