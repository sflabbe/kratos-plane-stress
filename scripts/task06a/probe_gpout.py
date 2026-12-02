import sys, os, math
sys.path.insert(0, os.environ["REPO"])
sys.path.insert(0, os.path.join(os.environ["REPO"], "scripts", "task06a"))
import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ConstitutiveLawsApplication as CLA
from element_harness import build_patch, set_bending, set_affine, element_forces, L, H
from kratos_section import INNER_LAWS

kappa = 2e-4
for elem_key in ("CSDSG3", "MITC4"):
    model, mp, props, strategy = build_patch(elem_key, INNER_LAWS["P"][0])
    set_bending(mp, kappa)
    forces = element_forces(mp)
    print(elem_key, "bending kappa=2e-4")
    for el in mp.Elements:
        for var, name in ((SMA.VON_MISES_STRESS_TOP_SURFACE, "vm_top"),
                          (SMA.VON_MISES_STRESS_MIDDLE_SURFACE, "vm_mid"),
                          (SMA.VON_MISES_STRESS_BOTTOM_SURFACE, "vm_bot"),
                          (CLA.PLASTIC_STRAIN_VECTOR_TOP_SURFACE, "ps_top"),
                          (CLA.PLASTIC_STRAIN_VECTOR_BOTTOM_SURFACE, "ps_bot")):
            out = el.CalculateOnIntegrationPoints(var, mp.ProcessInfo)
            print("  elem", el.Id, name, [([round(float(x), 8) for x in v] if hasattr(v, "__iter__") else round(float(v), 8)) for v in out])

D = 210000.0 / (1 - 0.3 ** 2)
z = H / 2
sig = (D * (z * kappa), D * 0.3 * (z * kappa), 0.0)
vm = math.sqrt(0.5 * ((sig[0] - sig[1]) ** 2 + sig[0] ** 2 + sig[1] ** 2))
print("expected vm at outer layers (z=+-h/2, kxx=kappa):", vm, " mid: 0.0")

# membrane case for comparison
model, mp, props, strategy = build_patch("MITC4", INNER_LAWS["P"][0])
set_affine(mp, 2e-4, -1e-4, 1e-4)
forces = element_forces(mp)
el = list(mp.Elements)[0]
out = el.CalculateOnIntegrationPoints(SMA.VON_MISES_STRESS_TOP_SURFACE, mp.ProcessInfo)
print("MITC4 affine vm_top:", [round(float(x), 8) for x in out])
