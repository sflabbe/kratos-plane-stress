"""Use the installed element and observe its existing serializer fields."""

import re

import KratosMultiphysics as KM
import KratosMultiphysics.ConstitutiveLawsApplication as CLA
import KratosMultiphysics.StructuralMechanicsApplication  # Registers MITC4.
import numpy as np
import task07bc1_trace as trace

from scripts.task07bb import native as N

DOFS = tuple(KM.KratosGlobals.GetVariable(name) for name in (
    "DISPLACEMENT_X", "DISPLACEMENT_Y", "DISPLACEMENT_Z",
    "ROTATION_X", "ROTATION_Y", "ROTATION_Z"))
REACTIONS = tuple(KM.KratosGlobals.GetVariable(name) for name in (
    "REACTION_X", "REACTION_Y", "REACTION_Z",
    "REACTION_MOMENT_X", "REACTION_MOMENT_Y", "REACTION_MOMENT_Z"))
STABILIZATION = KM.KratosGlobals.GetVariable("STABILIZATION_FACTOR")
EL_NAME = "MITCThickShellElement3D4N"


def field(snapshot, name, size, dynamic=False):
    head = f'"{name}"\n' + (f'"size"\n{size}\n' if dynamic else "")
    pattern = re.escape(head) + r'"E"\n([^\n]+)\n' * size
    return np.asarray([[float(x) for x in values] for values in re.findall(pattern, snapshot)])


class NativeElement:
    def __init__(self, nodes, stabilization, legacy=False, initialize=True):
        self.model = KM.Model()
        self.part = self.model.CreateModelPart("MITC4")
        for variable in (KM.DISPLACEMENT, KM.ROTATION, KM.REACTION, KM.REACTION_MOMENT,
                         KM.VOLUME_ACCELERATION):
            self.part.AddNodalSolutionStepVariable(variable)
        self.part.SetBufferSize(2)
        self.info = self.part.ProcessInfo
        self.info.SetValue(KM.DOMAIN_SIZE, 3)
        self.props = N.build_properties(self.part, density=7.85e-9)
        if legacy:
            self.props.SetValue(KM.CONSTITUTIVE_LAW, CLA.ThicknessIntegratedIsotropicConstitutiveLaw().Create(
                KM.Parameters('{"thickness_integration_points": 5}')))
            self.props.GetSubProperties()[0].SetValue(KM.CONSTITUTIVE_LAW,
                KM.KratosGlobals.GetConstitutiveLaw("PlaneStressJ2ProjectedLaw").Clone())
        if stabilization is not None:
            self.props.SetValue(STABILIZATION, stabilization)
        self.nodes = [self.part.CreateNewNode(i, *point) for i, point in enumerate(nodes, 1)]
        for node in self.nodes:
            for dof, reaction in zip(DOFS, REACTIONS, strict=True):
                node.AddDof(dof, reaction)
        self.element = self.part.CreateNewElement(EL_NAME, 1, [1, 2, 3, 4], self.props)
        if initialize:
            trace.initialize(self.element, self.info)

    def set_target(self, u):
        for node, values in zip(self.nodes, np.reshape(u, (4, 6)), strict=True):
            for dof, value in zip(DOFS, values, strict=True):
                node.SetSolutionStepValue(dof, float(value))

    def target(self):
        return np.array([node.GetSolutionStepValue(dof) for node in self.nodes for dof in DOFS])

    def begin(self):
        trace.begin_step(self.element, self.info)

    def update(self):
        trace.finalize_iteration(self.element, self.info)

    def finalize(self):
        trace.finalize_step(self.element, self.info)

    def system(self):
        lhs, rhs = KM.Matrix(), KM.Vector()
        self.element.CalculateLocalSystem(lhs, rhs, self.info)
        return np.array(lhs), np.array(rhs)

    def dump(self):
        return trace.snapshot(self.part).decode("utf-8")

    def surface_geometry(self):
        axes, weights = trace.surface_geometry(self.element)
        return np.asarray(axes), np.asarray(weights)

    def state(self, raw=None):
        raw = self.dump() if raw is None else raw
        eas = raw.split('"EAS"\n', 1)[1]
        result = {key: field(eas, key, size)[0] for key, size in
                  (("A0", 5), ("A1", 5), ("U0", 24), ("U1", 24), ("res", 5))}
        result["Hinv"] = field(eas, "Hinv", 25)[0].reshape(5, 5)
        result["L"] = field(eas, "mL", 120)[0].reshape(5, 24)
        return result

    def section_strains(self):
        return np.array(self.element.CalculateOnIntegrationPoints(N.SECTION_STRAIN, self.info))

    def section_output(self, variable):
        return np.asarray(self.element.CalculateOnIntegrationPoints(variable, self.info))

    def layer_output(self):
        raw = self.dump().split('"ConstitutiveLawVector"\n', 1)[1]
        stress = np.stack([field(raw, f"CommittedLayerStress{i}", 5) for i in range(N.POINTS)], axis=1)
        plastic = np.stack([field(raw, f"CommittedLayerPlastic{i}", 6)
                            for i in range(N.POINTS)], axis=1)
        dims = (4, N.POINTS)
        if stress.shape != (*dims, 5) or plastic.shape != (*dims, 6):
            raise RuntimeError(f"Unexpected serialized layer shapes: {stress.shape}, {plastic.shape}")
        return stress, plastic
