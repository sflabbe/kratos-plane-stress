"""Task 06a — reusable element-level harness (patch construction, prescribed
fields, force extraction). Import-safe; element_verify.py is the driver."""
import math
import os
import sys

REPO = os.environ.get("REPO", "/home/sebastian/task03a-kratos-v10.4.3/kratos-plane-stress")
sys.path.insert(0, REPO)
sys.path.insert(0, os.path.join(REPO, "scripts", "task06a"))

import KratosMultiphysics as KM
import KratosMultiphysics.ConstitutiveLawsApplication as CLA

from kratos_section import _inner_properties

L = 10.0          # patch side [mm]
H = 2.0           # thickness [mm]
NPTS = 5
H_MAX_PATCH = math.sqrt(2.0) * L

ELEMENTS = {
    "CSDSG3": "CSDSG3ThickShellLinearElement3D3N",
    "MITC4": "MITCThickShellElement3D4N",
    "CSDSG3cr": "CSDSG3ThickShellCorotationalElement3D3N",
    "MITC4cr": "MITCThickShellCorotationalElement3D4N",
}


def build_patch(element_key, inner_name, n_points=NPTS, thickness=H, update_positions=False):
    model = KM.Model()
    mp = model.CreateModelPart("Patch")
    mp.ProcessInfo.SetValue(KM.DOMAIN_SIZE, 3)
    mp.SetBufferSize(2)
    for v in (KM.DISPLACEMENT, KM.ROTATION, KM.REACTION, KM.REACTION_MOMENT, KM.VOLUME_ACCELERATION):
        mp.AddNodalSolutionStepVariable(v)
    for i, xy in enumerate(((0., 0.), (L, 0.), (L, L), (0., L)), 1):
        mp.CreateNewNode(i, xy[0], xy[1], 0.)
    utils = KM.VariableUtils()
    dofs = ((KM.DISPLACEMENT_X, KM.REACTION_X), (KM.DISPLACEMENT_Y, KM.REACTION_Y),
            (KM.DISPLACEMENT_Z, KM.REACTION_Z), (KM.ROTATION_X, KM.REACTION_MOMENT_X),
            (KM.ROTATION_Y, KM.REACTION_MOMENT_Y), (KM.ROTATION_Z, KM.REACTION_MOMENT_Z))
    for dof, reaction in dofs:
        utils.AddDof(dof, reaction, mp)
    props = mp.CreateNewProperties(1)
    props.SetValue(KM.THICKNESS, thickness)
    props.SetValue(KM.DENSITY, 0.0)
    outer = CLA.ThicknessIntegratedIsotropicConstitutiveLaw().Create(
        KM.Parameters('{"thickness_integration_points": %d}' % n_points))
    props.SetValue(KM.CONSTITUTIVE_LAW, outer)
    props.AddSubProperties(_inner_properties(mp, inner_name))
    ename = ELEMENTS[element_key]
    if "3D3N" in ename:
        mp.CreateNewElement(ename, 1, [1, 2, 3], props)
        mp.CreateNewElement(ename, 2, [1, 3, 4], props)
    else:
        mp.CreateNewElement(ename, 1, [1, 2, 3, 4], props)
    for node in mp.Nodes:
        for dof, _ in dofs:
            node.Fix(dof)
    scheme = KM.ResidualBasedIncrementalUpdateStaticScheme()
    builder = KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver())
    criterion = KM.ResidualCriteria(1e-8, 1e-8)
    strategy = KM.ResidualBasedNewtonRaphsonStrategy(mp, scheme, criterion, builder, 10, False, True, False)
    strategy.SetEchoLevel(0)
    strategy.Initialize()
    strategy.Check()
    mp.CloneTimeStep(1.)
    mp.ProcessInfo.SetValue(KM.STEP, 1)
    return model, mp, props, strategy


def _sync_positions(mp):
    """Corotational transformations read current nodal positions: make
    X = X0 + DISPLACEMENT."""
    for node in mp.Nodes:
        ux = node.GetSolutionStepValue(KM.DISPLACEMENT_X, 0)
        uy = node.GetSolutionStepValue(KM.DISPLACEMENT_Y, 0)
        uz = node.GetSolutionStepValue(KM.DISPLACEMENT_Z, 0)
        node.X = node.X0 + ux
        node.Y = node.Y0 + uy
        node.Z = node.Z0 + uz


def set_affine(mp, ex, ey, g, corotational=False):
    for node in mp.Nodes:
        node.SetSolutionStepValue(KM.DISPLACEMENT_X, 0, ex * node.X0 + 0.5 * g * node.Y0)
        node.SetSolutionStepValue(KM.DISPLACEMENT_Y, 0, ey * node.Y0 + 0.5 * g * node.X0)
        node.SetSolutionStepValue(KM.DISPLACEMENT_Z, 0, 0.0)
        for r in (KM.ROTATION_X, KM.ROTATION_Y, KM.ROTATION_Z):
            node.SetSolutionStepValue(r, 0, 0.0)
    if corotational:
        _sync_positions(mp)


def set_bending(mp, kappa, corotational=False):
    """Pure-curvature field: theta_y = kappa*x, w = 0 (kxx = kappa, no membrane)."""
    for node in mp.Nodes:
        node.SetSolutionStepValue(KM.DISPLACEMENT_X, 0, 0.0)
        node.SetSolutionStepValue(KM.DISPLACEMENT_Y, 0, 0.0)
        node.SetSolutionStepValue(KM.DISPLACEMENT_Z, 0, 0.0)
        node.SetSolutionStepValue(KM.ROTATION_X, 0, 0.0)
        node.SetSolutionStepValue(KM.ROTATION_Y, 0, kappa * node.X0)
        node.SetSolutionStepValue(KM.ROTATION_Z, 0, 0.0)
    if corotational:
        _sync_positions(mp)


def element_forces(mp):
    forces = {int(n.Id): [0.0] * 6 for n in mp.Nodes}
    for element in mp.Elements:
        size = 6 * len(element.GetGeometry())
        lhs, rhs = KM.Matrix(size, size), KM.Vector(size)
        element.CalculateLocalSystem(lhs, rhs, mp.ProcessInfo)
        for i, node in enumerate(element.GetGeometry()):
            for j in range(6):
                forces[int(node.Id)][j] -= float(rhs[6 * i + j])
    return forces


def right_edge_nodes(mp):
    return [int(n.Id) for n in mp.Nodes if abs(n.X0 - L) < 1e-12]
