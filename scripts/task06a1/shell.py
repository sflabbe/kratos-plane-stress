"""Prescribed-DOF static fixtures and read-only views of real shell sections."""
import re
import sys
from pathlib import Path

import numpy as np

from element_harness import ELEMENTS, _sync_positions
from kratos_section import CLA, KM, SMA, _inner_properties, quadrature
from section import H

L = 10.
NPTS = 5
Z, W = map(np.array, quadrature(NPTS, H))
DOFS = ((KM.DISPLACEMENT_X, KM.REACTION_X), (KM.DISPLACEMENT_Y, KM.REACTION_Y),
        (KM.DISPLACEMENT_Z, KM.REACTION_Z), (KM.ROTATION_X, KM.REACTION_MOMENT_X),
        (KM.ROTATION_Y, KM.REACTION_MOMENT_Y), (KM.ROTATION_Z, KM.REACTION_MOMENT_Z))


def trace_module(directory):
    sys.path.insert(0, str(Path(directory).resolve()))
    import task06a1_trace
    return task06a1_trace


class Fixture:
    def __init__(self, family, law, corotational, count=1, drilling=None):
        self.family, self.corotational = family, corotational
        self.model = KM.Model()
        self.mp = mp = self.model.CreateModelPart("ShellVerification")
        mp.ProcessInfo[KM.DOMAIN_SIZE] = 3
        mp.SetBufferSize(2)
        for v in (KM.DISPLACEMENT, KM.ROTATION, KM.REACTION, KM.REACTION_MOMENT, KM.VOLUME_ACCELERATION):
            mp.AddNodalSolutionStepVariable(v)
        xy = [(0., 0.), (L, 0.), (L, L), (0., L)]
        if family == "CSDSG3":
            xy = xy[:3]
        self.node_count = len(xy)
        for group in range(count):
            for i, (x, y) in enumerate(xy, 1):
                mp.CreateNewNode(group * len(xy) + i, x + group * 2 * L, y, 0.)
        utils = KM.VariableUtils()
        for dof, reaction in DOFS:
            utils.AddDof(dof, reaction, mp)
        for n in mp.Nodes:
            for dof, _ in DOFS:
                n.Fix(dof)
        self.props = props = mp.CreateNewProperties(1)
        props[KM.THICKNESS] = H
        props[KM.DENSITY] = 0.
        if drilling is not None:
            props[KM.STABILIZATION_FACTOR] = drilling
        props[KM.CONSTITUTIVE_LAW] = CLA.ThicknessIntegratedIsotropicConstitutiveLaw().Create(
            KM.Parameters('{"thickness_integration_points": 5}'))
        props.AddSubProperties(_inner_properties(mp, law))
        name = ELEMENTS[family + ("cr" if corotational else "")]
        for group in range(count):
            element = mp.CreateNewElement(name, group + 1,
                                          list(range(group * len(xy) + 1, (group + 1) * len(xy) + 1)), props)
            assert element.Properties is props
        self.scheme = SMA.StructuralMechanicsStaticScheme(KM.Parameters('{"projection_variables_list": []}'))
        builder = KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver())
        criterion = KM.ResidualCriteria(1e-8, 1e-8)
        self.strategy = KM.ResidualBasedNewtonRaphsonStrategy(
            mp, self.scheme, criterion, builder, 10, True, True, corotational)
        self.strategy.SetEchoLevel(0)
        self.strategy.Initialize()
        self.strategy.Check()

    def step(self, step, field, preassemble_compatible=False):
        mp = self.mp
        mp.CloneTimeStep(float(step))
        mp.ProcessInfo[KM.STEP] = step
        for node in mp.Nodes:
            X = np.array([node.X0, node.Y0, node.Z0])
            u, rv = field(X, (node.Id - 1) // self.node_count)
            node.SetSolutionStepValue(KM.DISPLACEMENT, KM.Array3(u.tolist()))
            node.SetSolutionStepValue(KM.ROTATION, KM.Array3(rv.tolist()))
        if self.corotational:
            _sync_positions(mp)
        self.strategy.InitializeSolutionStep()
        self.strategy.Predict()
        self.rhs_before_rotation_update = self.residuals()
        if preassemble_compatible:
            # MITC4 needs a valid EAS linearization before the scheme callback.
            # The RHS read above provides it using the actual element interface.
            self.scheme.FinalizeNonLinIteration(mp, KM.CompressedMatrix(), KM.Vector(), KM.Vector())
        if not self.strategy.SolveSolutionStep():
            raise RuntimeError(f"Static strategy failed at step {step}")
        self.strategy.FinalizeSolutionStep()
        reactions = np.array([[*n.GetSolutionStepValue(KM.REACTION), *n.GetSolutionStepValue(KM.REACTION_MOMENT)]
                              for n in mp.Nodes])
        return reactions

    def residuals(self):
        rows = []
        for element in self.mp.Elements:
            rhs = KM.Vector(6 * self.node_count)
            element.CalculateLocalSystem(KM.Matrix(6 * self.node_count, 6 * self.node_count), rhs,
                                         self.mp.ProcessInfo)
            rows.append(np.array(list(rhs)).reshape(-1, 6))
        return np.concatenate(rows)


def vector_matches(text, tag, size, dynamic=True):
    head = f'"{tag}"\n' + (f'"size"\n{size}\n' if dynamic else "")
    pattern = re.escape(head) + r'"E"\n([^\n]+)\n' * size
    return np.asarray([[float(x) for x in values] for values in re.findall(pattern, text)])


def rotation_quaternions(text, count):
    fields = re.findall(r'"QN_conv"\n(.*?)"RV_conv"\n', text, flags=re.S)
    quaternions = [vector_matches(field, "mQuaternionValues", 4, dynamic=False) for field in fields]
    assert len(quaternions) == 1 and len(quaternions[0]) == count
    return quaternions[0]


def section_history(text, point_count, element_count):
    # MITC4 also serializes legacy BaseShellElement sections. Its active
    # wrapper instances are the ones under the derived ConstitutiveLawVector.
    blocks = text.split('"ConstitutiveLawVector"\n')[1:]
    assert len(blocks) == element_count
    keys = {"strain": ("CommittedStrain", 3), "stress": ("CommittedStress", 3),
            "plastic": ("CommittedPlasticStrainTensor", 4)}
    for block in blocks:
        sections = block.split('"ConstitutiveLaws"\n')[1:point_count+1]
        assert len(sections) == point_count
        output = {}
        for key, (tag, size) in keys.items():
            output[key] = np.array([vector_matches(sec, tag, size)[:NPTS] for sec in sections])
            assert output[key].shape == (point_count, NPTS, size)
        for key, tag in (("alpha", "EquivalentPlasticStrain"), ("dissipation", "PlasticDissipation")):
            output[key] = np.array([[float(v) for v in re.findall(f'"{tag}"\n([^\n]+)', sec)[:NPTS]]
                                    for sec in sections])
            assert output[key].shape == (point_count, NPTS)
        yield output


def square_kinematics(u, alpha):
    """MITC4 for a flat axis-aligned square, with actual serialized U1/A1.

    Use Q4 shape gradients, the five EAS modes and edge-midpoint MITC
    shear ties. The section order is (ex, ey, gxy, kx, ky, kxy, gyz, gxz).
    """
    a = 1. / np.sqrt(3.)
    signs = np.array([[-1., -1.], [1., -1.], [1., 1.], [-1., 1.]])
    u = u.reshape(4, 6)
    w, rx, ry = u[:, 2], u[:, 3], u[:, 4]
    ties_x = [(w[1] - w[0]) / L + .5 * (ry[0] + ry[1]),
              (w[2] - w[3]) / L + .5 * (ry[3] + ry[2])]
    ties_y = [(w[3] - w[0]) / L - .5 * (rx[0] + rx[3]),
              (w[2] - w[1]) / L - .5 * (rx[1] + rx[2])]
    q, drills = [], []
    for xi, eta in signs * a:
        N = (1 + signs[:, 0] * xi) * (1 + signs[:, 1] * eta) / 4.
        dx = signs[:, 0] * (1 + signs[:, 1] * eta) / (2 * L)
        dy = signs[:, 1] * (1 + signs[:, 0] * xi) / (2 * L)
        modes = np.array([[xi, 0, 0, 0, xi * eta], [0, eta, 0, 0, -xi * eta],
                          [0, 0, xi, eta, xi*xi-eta*eta]]) / (L/2)**2
        e = np.array([dx @ u[:, 0], dy @ u[:, 1], dy @ u[:, 0] + dx @ u[:, 1]]) + modes @ alpha
        k = [dx @ ry, -dy @ rx, dy @ ry - dx @ rx]
        shear_y = np.dot([1-xi, 1+xi], ties_y) / 2.
        shear_x = np.dot([1-eta, 1+eta], ties_x) / 2.
        drills.append(.5 * (dx @ u[:, 1] - dy @ u[:, 0]) - N @ u[:, 5])
        q.append([*e, *k, shear_y, shear_x])
    return np.asarray(q), np.asarray(drills)


def observations(fixture, native, text):
    if fixture.family == "CSDSG3":
        for el in fixture.mp.Elements:
            q = np.asarray(native.triangle_strains(el, fixture.corotational, True))
            without_drill = np.asarray(native.triangle_strains(el, fixture.corotational, False))
            yield q, q[:, :3] - without_drill[:, :3]
    else:
        u = vector_matches(text, "U1", 24, dynamic=False)
        alpha = vector_matches(text, "A1", 5, dynamic=False)
        assert len(u) == len(alpha) == fixture.mp.NumberOfElements()
        for ue, ae in zip(u, alpha):
            yield square_kinematics(ue, ae)
