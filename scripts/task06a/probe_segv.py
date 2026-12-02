import sys, os, math
sys.path.insert(0, os.environ["REPO"])
sys.path.insert(0, os.path.join(os.environ["REPO"], "scripts", "task06a"))
import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ConstitutiveLawsApplication as CLA
from element_harness import build_patch, set_bending, element_forces, L, H, NPTS
from kratos_section import INNER_LAWS, RefSection

print("step 1: build CSDSG3 with E (Kirchhoff)", flush=True)
model, mp, props, strategy = build_patch("CSDSG3", INNER_LAWS["E"][0])
print("step 2: set bending", flush=True)
set_bending(mp, 2e-4)
print("step 3: forces", flush=True)
forces = element_forces(mp)
print("step 4: ref commit", flush=True)
ref = RefSection("native", H, NPTS, math.sqrt(2.0) * L, INNER_LAWS["E"][0])
ref.commit((0, 0, 0, 2e-4, 0, 0, 0, 0), 1)
print("step 5: gp outputs", flush=True)
for el in mp.Elements:
    vm_t = el.CalculateOnIntegrationPoints(SMA.VON_MISES_STRESS_TOP_SURFACE, mp.ProcessInfo)
    print("  elem", el.Id, "vm_top", [float(x) for x in vm_t], flush=True)
    ps_t = el.CalculateOnIntegrationPoints(CLA.PLASTIC_STRAIN_VECTOR_TOP_SURFACE, mp.ProcessInfo)
    print("  elem", el.Id, "ps_top", [[float(x) for x in v] for v in ps_t], flush=True)
print("done", flush=True)
