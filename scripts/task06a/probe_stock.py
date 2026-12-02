import sys, os, math
sys.path.insert(0, os.environ["REPO"])
sys.path.insert(0, os.path.join(os.environ["REPO"], "scripts", "task06a"))
import KratosMultiphysics as KM
from kratos_section import SectionNative, NativeLayerPoint, INNER_LAWS, quadrature, E, NU, FY

H, NPTS = 2.0, 5
s = math.sin(2 * math.pi * 0.125)
gen8 = (0.004 * s, 0.002 * s, 0.002 * s, 0, 0, 0, 0, 0)
print("gen8:", gen8, "layer0 eps:", (gen8[0] + 1.0 * gen8[3], gen8[1], gen8[2]))

sec = SectionNative(INNER_LAWS["S"][0], H, NPTS)
sec.init_step(gen8, 1)
sw, _ = sec.response(gen8, compute_tangent=False)
print("wrapper trial:", ["%.6g" % v for v in sw])
sec.commit(gen8)

pt = NativeLayerPoint(INNER_LAWS["S"][0])
eps = (gen8[0] + 1.0 * gen8[3], gen8[1], gen8[2])
pt.init_step(eps, 1)
sp, _ = pt.response(eps)
print("direct native top layer:", ["%.6g" % v for v in sp])
pt.commit(eps)

# without init_step
pt2 = NativeLayerPoint(INNER_LAWS["S"][0])
sp2, _ = pt2.response(eps)
print("direct native no-init:", ["%.6g" % v for v in sp2])

# elastic prediction
D = E / (1 - NU * NU)
print("elastic pred top:", D * (eps[0] + NU * eps[1]), D * (eps[1] + NU * eps[0]), E / (2 * (1 + NU)) * eps[2])
