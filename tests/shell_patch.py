"""Affine membrane patch, 4 nodes; 2 TRI3 shells or 1 MITC4 shell.
All DOFs prescribed; assemble element residuals without inverting a stiffness
matrix. This deliberately avoids the genuine singular slack NENT tangent.
"""
import argparse
from tests.common import KM, CLA, LAW_NAMES, MaterialPoint, set_material


def run(name, element_type='tri3', strain=None):
    if strain is None:
        strain = (-.0001, -.0001, 0.) if name == 'no-tension' else (.002, .002, 0.)
    length, thickness = 10., 2.
    model = KM.Model()
    mp = model.CreateModelPart('MembranePatch')
    mp.ProcessInfo.SetValue(KM.DOMAIN_SIZE, 3)
    mp.SetBufferSize(2)
    for v in (KM.DISPLACEMENT, KM.ROTATION, KM.REACTION, KM.REACTION_MOMENT, KM.VOLUME_ACCELERATION):
        mp.AddNodalSolutionStepVariable(v)
    for i, xy in enumerate(((0.,0.), (length,0.), (length,length), (0.,length)), 1):
        mp.CreateNewNode(i, *xy, 0.)
    utils = KM.VariableUtils()
    dofs = ((KM.DISPLACEMENT_X, KM.REACTION_X), (KM.DISPLACEMENT_Y, KM.REACTION_Y),
            (KM.DISPLACEMENT_Z, KM.REACTION_Z), (KM.ROTATION_X, KM.REACTION_MOMENT_X),
            (KM.ROTATION_Y, KM.REACTION_MOMENT_Y), (KM.ROTATION_Z, KM.REACTION_MOMENT_Z))
    for dof, reaction in dofs:
        utils.AddDof(dof, reaction, mp)
    props = mp.CreateNewProperties(1)
    props.SetValue(KM.THICKNESS, thickness)
    if element_type == 'mitc4':
        props.SetValue(KM.DENSITY, 0.)
        props.SetValue(KM.CONSTITUTIVE_LAW, CLA.ThicknessIntegratedIsotropicConstitutiveLaw())
        inner = mp.CreateNewProperties(2)
        set_material(inner, name)
        props.AddSubProperties(inner)
        mp.CreateNewElement('MITCThickShellElement3D4N', 1, [1,2,3,4], props)
    else:
        set_material(props, name)
        mp.CreateNewElement('ShellThinElement3D3N', 1, [1,2,3], props)
        mp.CreateNewElement('ShellThinElement3D3N', 2, [1,3,4], props)
    for node in mp.Nodes:
        for dof, _ in dofs:
            node.Fix(dof)
    # Scheme drives element initialization and solution-step lifecycle. No
    # Newton solve is necessary: all nodal kinematics are prescribed.
    scheme = KM.ResidualBasedIncrementalUpdateStaticScheme()
    builder = KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver())
    criterion = KM.ResidualCriteria(1e-8, 1e-8)
    strategy = KM.ResidualBasedNewtonRaphsonStrategy(
        mp, scheme, criterion, builder, 10, False, True, False)
    strategy.SetEchoLevel(0)
    # MITC4 checks the integration-point laws created during initialization.
    strategy.Initialize()
    strategy.Check()
    mp.CloneTimeStep(1.)
    mp.ProcessInfo.SetValue(KM.STEP, 1)
    ex, ey, g = strain
    for node in mp.Nodes:
        node.SetSolutionStepValue(KM.DISPLACEMENT_X, 0, ex*node.X0 + .5*g*node.Y0)
        node.SetSolutionStepValue(KM.DISPLACEMENT_Y, 0, ey*node.Y0 + .5*g*node.X0)
    scheme.InitializeSolutionStep(mp, KM.CompressedMatrix(), KM.Vector(), KM.Vector())
    scheme.InitializeNonLinIteration(mp, KM.CompressedMatrix(), KM.Vector(), KM.Vector())
    # Direct element calls use the native element response (including thickness integration).
    forces = {int(n.Id): [0., 0.] for n in mp.Nodes}
    for element in mp.Elements:
        size = 6 * len(element.GetGeometry())
        lhs, rhs = KM.Matrix(size, size), KM.Vector(size)
        element.CalculateLocalSystem(lhs, rhs, mp.ProcessInfo)
        for i, node in enumerate(element.GetGeometry()):
            for j in range(2):
                forces[int(node.Id)][j] -= float(rhs[6*i+j])
    sx = (forces[2][0]+forces[3][0])/(thickness*length)
    sy = (forces[3][1]+forces[4][1])/(thickness*length)
    tx = (forces[2][1]+forces[3][1])/(thickness*length)
    equilibrium = tuple(sum(f[i] for f in forces.values()) for i in range(2))
    expected, _ = MaterialPoint(name).evaluate(strain)
    return (sx, sy, tx), expected, equilibrium


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--law', choices=LAW_NAMES, default='projected')
    parser.add_argument('--element', choices=('tri3','mitc4'), default='tri3')
    args = parser.parse_args()
    stress, expected, balance = run(args.law, args.element)
    print('Shell stress from nodal internal forces [MPa]:', stress)
    print('Material point stress [MPa]:', expected)
    print('Net internal force [N]:', balance)
    if max(abs(x-y) for x,y in zip(stress,expected)) > .05 or max(map(abs,balance)) > .1:
        raise SystemExit('Patch check FAILED')
    print('Patch check PASS')


if __name__ == '__main__':
    main()
