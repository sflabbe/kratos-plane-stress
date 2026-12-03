"""Verification-only kinematics process shared by the section examples.

The process applies an analytic displacement and rotation field to the
constrained nodes of one sub-model part. It exists so the canonical examples do
not need one assign_vector_variable_process entry per node and step; the applied
field is visible in ProjectParameters.json.
"""

import KratosMultiphysics as KM


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise TypeError("expected settings to be a Parameters object")
    return PrescribedKinematicsProcess(model, settings["Parameters"])


class PrescribedKinematicsProcess(KM.Process):
    """u = eps . x + w and theta = kappa . x for the prescribed shell fields."""

    def __init__(self, model, settings):
        super().__init__()
        self.model_part = model[settings["model_part_name"].GetString()]
        self.steps = settings["steps"].GetInt()
        self.step = 0
        membrane = settings["membrane"].GetVector()
        curvature = settings["curvature"].GetVector()
        self.exx, self.eyy, self.gxy = membrane[0], membrane[1], membrane[2]
        self.kxx, self.kyy, self.kxy = curvature[0], curvature[1], curvature[2]
        self.wx = settings["transverse_displacement_gradient"].GetVector()

    def ExecuteInitializeSolutionStep(self):
        # The prescribed ramp is advanced by one step per call; the pinned static
        # solver updates TIME and DELTA_TIME only inside SolveSolutionStep, so the
        # step counter is the only time source available before assembly.
        self.step += 1
        factor = min(1.0, self.step / self.steps)
        for node in self.model_part.Nodes:
            x, y = node.X, node.Y
            ux = factor * (self.exx * x + 0.5 * self.gxy * y)
            uy = factor * (self.eyy * y + 0.5 * self.gxy * x)
            uz = factor * (self.wx[0] * x + self.wx[1] * y +
                           0.5 * self.kxx * x * x + self.kxy * x * y +
                           0.5 * self.kyy * y * y)
            rotation = KM.Vector([factor * (-self.kyy * y), factor * (self.kxx * x), 0.0])
            node.SetSolutionStepValue(KM.DISPLACEMENT, 0, KM.Vector([ux, uy, uz]))
            node.SetSolutionStepValue(KM.ROTATION, 0, rotation)
