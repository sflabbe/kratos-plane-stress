import sys, os, math
sys.path.insert(0, os.environ["REPO"])
sys.path.insert(0, os.path.join(os.environ["REPO"], "scripts", "task06a"))
import KratosMultiphysics as KM
from kratos_section import SectionNative, RefSection, INNER_LAWS, quadrature, stenberg_factor, E, NU, FY, G_MOD
from verification.scientific_reference import modal_be_step

H, NPTS, H_MAX = 2.0, 5, math.sqrt(2.0)
gen8 = (0, 0, 0, 0.003, 0, 0, 0, 0)

sec = SectionNative(INNER_LAWS["P"][0], H, NPTS)
sec.init_step(gen8, 1)
sec.response(gen8, compute_tangent=False)
sec.commit(gen8)
_, t_w = sec.response(gen8, compute_tangent=True)

ref = RefSection("modal", H, NPTS, H_MAX)
ref.commit(gen8, 1)

# per-layer: native projected law tangent vs modal FD tangent
from kratos_section import NativeLayerPoint
coords, weights = quadrature(NPTS, H)
for li, z in enumerate(coords):
    eps = (gen8[0] + z * gen8[3], gen8[1] + z * gen8[4], gen8[2] + z * gen8[5])
    # native projected point
    pt = NativeLayerPoint(INNER_LAWS["P"][0])
    # commit the same history: single step to eps
    pt.init_step(eps, 1)
    pt.response(eps)
    pt.commit(eps)
    _, D_nat = pt.response(eps, tangent=True)
    # modal layer after same commit
    layer = ref.layers[li]
    # modal FD tangent (plastic side if plastic)
    st0 = modal_be_step(layer.stress, layer.prev, eps, E, NU, FY)
    d = 1e-6
    D_mod = [[0.0]*3 for _ in range(3)]
    for j in range(3):
        ep = list(eps); ep[j] += d
        em = list(eps); em[j] -= d
        if st0["plastic"]:
            ep2 = list(eps); ep2[j] += 3*d
            sp = modal_be_step(layer.stress, layer.prev, ep2, E, NU, FY)["stress"]
            sm = modal_be_step(layer.stress, layer.prev, ep, E, NU, FY)["stress"]
            dd = 2*d
        else:
            sp = modal_be_step(layer.stress, layer.prev, ep, E, NU, FY)["stress"]
            sm = modal_be_step(layer.stress, layer.prev, em, E, NU, FY)["stress"]
            dd = 2*d
        for i in range(3):
            D_mod[i][j] = (sp[i]-sm[i])/dd
    print(f"layer {li} z={z:+.2f} plastic={st0['plastic']}")
    print("  D_nat:", [[f'{v:.4g}' for v in row] for row in D_nat])
    print("  D_mod:", [[f'{v:.4g}' for v in row] for row in D_mod])
    dn = max(abs(D_nat[i][j]-D_mod[i][j]) for i in range(3) for j in range(3))
    print("  max diff:", dn)

print("wrapper tangent 8x8:")
for i in range(8):
    print("  ", [f"{t_w[i][j]:.6g}" for j in range(8)])
