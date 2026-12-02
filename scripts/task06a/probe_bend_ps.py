import sys, os, math
sys.path.insert(0, os.environ["REPO"])
sys.path.insert(0, os.path.join(os.environ["REPO"], "scripts", "task06a"))
import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ConstitutiveLawsApplication as CLA
from element_harness import build_patch, set_bending, L, H, NPTS, H_MAX_PATCH
from kratos_section import E, NU, FY, INNER_LAWS, RefSection, quadrature
from verification.scientific_reference import modal_be_step

REF_KIND = {"P": "modal", "C": "modal", "S": "native", "E": "native"}
kappa = 3e-3
gen8 = (0, 0, 0, kappa, 0, 0, 0, 0)
coords, weights = quadrature(NPTS, H)
print("coords:", coords)
for cfg in ("P", "C"):
    inner_name = INNER_LAWS[cfg][0]
    ref = RefSection(REF_KIND[cfg], H, NPTS, H_MAX_PATCH, inner_name)
    ref.commit(gen8, 1)
    # modal reference plastic strains per layer
    ep_layers = [[0.0, 0.0, 0.0] for _ in range(NPTS)]
    stress_l = [(0.0, 0.0, 0.0)] * NPTS
    prev_l = [(0.0, 0.0, 0.0)] * NPTS
    for z, li in zip(coords, range(NPTS)):
        eps = ref.layer_strain(gen8, z)
        st = modal_be_step(stress_l[li], prev_l[li], eps, E, NU, FY)
        prev_l[li] = eps
        stress_l[li] = st["stress"]
        ep_layers[li] = [st["dep"][0], st["dep"][1], 2.0 * st["dep"][3]]
    print(cfg, "modal ep top layer0:", ep_layers[0], " bot:", ep_layers[-1])
    for elem_key in ("CSDSG3", "MITC4"):
        model, mp, props, strategy = build_patch(elem_key, inner_name)
        set_bending(mp, kappa)
        from element_harness import element_forces
        element_forces(mp)
        for el in mp.Elements:
            ps_t = el.CalculateOnIntegrationPoints(CLA.PLASTIC_STRAIN_VECTOR_TOP_SURFACE, mp.ProcessInfo)
            ps_b = el.CalculateOnIntegrationPoints(CLA.PLASTIC_STRAIN_VECTOR_BOTTOM_SURFACE, mp.ProcessInfo)
            print(elem_key, cfg, "elem ps_top gp0:", [float(x) for x in ps_t[0]], " ps_bot gp0:", [float(x) for x in ps_b[0]])
