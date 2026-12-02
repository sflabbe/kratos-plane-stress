import sys, os, math
sys.path.insert(0, os.environ["REPO"])
sys.path.insert(0, os.path.join(os.environ["REPO"], "scripts", "task06a"))
import KratosMultiphysics as KM
from element_harness import build_patch, element_forces, L
from kratos_section import INNER_LAWS

angle = 0.3
for elem_key in ("CSDSG3cr", "MITC4cr"):
    for rot_sign in (+1, -1, 0):
        for do_finalize in (True, False):
            model, mp, props, strategy = build_patch(elem_key, INNER_LAWS["P"][0])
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
                node.SetSolutionStepValue(KM.ROTATION_X, 0, 0.0)
                node.SetSolutionStepValue(KM.ROTATION_Y, 0, 0.0)
            if do_finalize:
                strategy.InitializeNonLinIteration()
                strategy.FinalizeNonLinearIteration()
            forces = element_forces(mp)
            maxf = max(abs(v) for f in forces.values() for v in f)
            print(f"{elem_key} rot_sign={rot_sign:+d} finalize={do_finalize} maxf={maxf:.6g}", flush=True)
