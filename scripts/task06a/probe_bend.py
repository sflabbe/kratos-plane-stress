import sys, os, math
sys.path.insert(0, os.environ["REPO"])
sys.path.insert(0, os.path.join(os.environ["REPO"], "scripts", "task06a"))
import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from element_harness import build_patch, set_bending, element_forces, right_edge_nodes, L, H, NPTS
from kratos_section import RefSection, INNER_LAWS

kappa = 2e-4
for elem_key in ("CSDSG3", "MITC4"):
    model, mp, props, strategy = build_patch(elem_key, INNER_LAWS["P"][0])
    set_bending(mp, kappa)
    forces = element_forces(mp)
    re = right_edge_nodes(mp)
    print(elem_key, "right edge nodes:", re)
    for nid, f in sorted(forces.items()):
        print("  node", nid, ["%.6g" % v for v in f])
    My = sum(forces[n][4] for n in re)
    Fz = sum(f[2] for f in forces.values())
    Fx = sum(forces[n][0] for n in re)
    ref = RefSection("modal", H, NPTS, math.sqrt(2.0) * L)
    s_ref, _ = ref.trial((0, 0, 0, kappa, 0, 0, 0, 0))
    print("  My_right =", My, " Mxx_ref*L =", s_ref[3] * L, " Fz_total =", Fz, " Fx_right =", Fx)
    print("  ref section:", ["%.6g" % v for v in s_ref])
    for el in mp.Elements:
        out = []
        try:
            el.CalculateOnIntegrationPoints(SMA.VON_MISES_STRESS_TOP_SURFACE, out, mp.ProcessInfo)
            print("  elem", el.Id, "gp vm_top:", [round(float(x), 6) for x in out])
        except Exception as e:
            print("  elem", el.Id, "vm_top FAIL:", repr(e)[:80])
