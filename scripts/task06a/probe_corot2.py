import sys, os, math
sys.path.insert(0, os.environ["REPO"])
sys.path.insert(0, os.path.join(os.environ["REPO"], "scripts", "task06a"))
import KratosMultiphysics as KM
from element_harness import build_patch, element_forces, L
from kratos_section import INNER_LAWS

angle = 0.3

def run(elem_key, mode, rot_sign=+1):
    model, mp, props, strategy = build_patch(elem_key, INNER_LAWS["P"][0])
    if mode == "rigid_rotation":
        c, s = math.cos(angle), math.sin(angle)
        for node in mp.Nodes:
            x, y = node.X0, node.Y0
            node.X = c * x - s * y
            node.Y = s * x + c * y
            node.Z = 0.0
            node.SetSolutionStepValue(KM.DISPLACEMENT_X, 0, node.X - x)
            node.SetSolutionStepValue(KM.DISPLACEMENT_Y, 0, node.Y - y)
            node.SetSolutionStepValue(KM.DISPLACEMENT_Z, 0, 0.0)
            node.SetSolutionStepValue(KM.ROTATION_Z, 0, rot_sign * angle)
    elif mode == "translation":
        for node in mp.Nodes:
            node.X = node.X0 + 0.7
            node.Y = node.Y0 - 0.4
            node.Z = node.Z0 + 0.2
            node.SetSolutionStepValue(KM.DISPLACEMENT_X, 0, 0.7)
            node.SetSolutionStepValue(KM.DISPLACEMENT_Y, 0, -0.4)
            node.SetSolutionStepValue(KM.DISPLACEMENT_Z, 0, 0.2)
    elif mode == "elastic":
        for node in mp.Nodes:
            ux = 2e-4 * node.X0
            node.X = node.X0 + ux
            node.SetSolutionStepValue(KM.DISPLACEMENT_X, 0, ux)
    strategy.InitializeSolutionStep()
    strategy.Solve()
    forces = element_forces(mp)
    maxr = max(abs(v) for f in forces.values() for v in f)
    print(f"  direct forces max={maxr:.6g}", flush=True)
    maxr = 0.0
    for n in mp.Nodes:
        for v in (KM.REACTION_X, KM.REACTION_Y, KM.REACTION_Z, KM.REACTION_MOMENT_X, KM.REACTION_MOMENT_Y, KM.REACTION_MOMENT_Z):
            maxr = max(maxr, abs(n.GetSolutionStepValue(v, 0)))
    reac = {int(n.Id): [n.GetSolutionStepValue(v, 0) for v in (KM.REACTION_X, KM.REACTION_Y, KM.REACTION_Z)] for n in mp.Nodes}
    print(f"{elem_key} {mode} rot_sign={rot_sign:+d} max|reaction|={maxr:.6g} reactions={ {k: [round(x,6) for x in v] for k,v in reac.items()} }", flush=True)

for elem_key in ("CSDSG3cr", "MITC4cr"):
    run(elem_key, "translation")
    for rs in (+1, -1, 0):
        run(elem_key, "rigid_rotation", rs)
    run(elem_key, "elastic")
