"""Bounded native static gallery and shared-normal-rotation mesh study."""

import argparse
from pathlib import Path

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import numpy as np
import task06b_newton

from scripts.task07bb import native as N
from scripts.task07bb.portable import write
from scripts.task07bc1.campaign import Evidence
from scripts.task07bc1.drilling import rotation_amplitude
from scripts.task07bc1.fixtures import nodes, targets
from scripts.task07bc1.native_element import DOFS, EL_NAME, REACTIONS, STABILIZATION
from scripts.task07bc1.operators import Operators
from scripts.task07bc1.reference import Reference, norm
from scripts.task07bc1b.acceptance import reject, validate, variables
from scripts.task07bc1b.native import unpack_trial
from scripts.task07bc1c.oracle import NORMAL, moment_force, response
from scripts.taskc02.fail_fast import AcceptanceGuard, UnacceptedStep


def element_maps(cells):
    return np.array([[6*i+d for i in cell for d in range(6)] for cell in cells])


def references(ops, thickness):
    result = [Reference(geometry) for geometry in ops]
    if thickness != N.THICKNESS:
        for ref in result:
            ref.sections = [N.NativeSection(thickness) for _ in ref.ops.weights]
    return result


def fixture(name, geometry, target, free, factors, ratios=(1.,), impose_drill=False):
    xy = nodes(geometry)
    ops = Operators(xy)
    prefix, final = targets(ops, target)
    steps = [*prefix, *(ratio * final for ratio in ratios)]
    if impose_drill:
        steps = [u + rotation_amplitude(ops, .004 * (i+1)/len(steps)) for i, u in enumerate(steps)]
    return dict(name=name, nodes=xy, cells=np.arange(4).reshape(1, 4), steps=steps,
                free=free, thickness=N.THICKNESS, factors=factors, resolution=1,
                geometry=geometry, compatible_prescribed_rotations=(name == "S-C01"))


def mesh(resolution, distorted, thickness):
    n = resolution
    axis = np.linspace(0, 20, n+1)
    points = np.array([(x, y, 0.) for y in axis for x in axis])
    cells = []
    for j in range(n):
        for i in range(n):
            start = j*(n+1)+i
            cells.append((start, start+1, start+n+2, start+n+1))
    if distorted:
        for j in range(1, n):
            for i in range(1, n):
                points[j*(n+1)+i, :2] += (20/n)*np.array([.15*(-1)**(i+j), .12*(-1)**i])
    x, y = points[:, :2].T
    field = np.zeros((len(points), 6))
    field[:, 0] = .00035*x + .00045*y + .00036*x*y/20
    field[:, 1] = .00011*y + .00028*x*x/20
    field[:, 5] = .00028*x/20 - .5*(.00045 + .00036*x/20)
    free = [6*i + d for i, (x_i, _) in enumerate(points[:, :2]) if x_i > 0. for d in (0, 1)]
    geometry = "moderately_distorted" if distorted else "regular"
    return dict(name="S-C06", nodes=points, cells=np.array(cells),
                steps=[.5*field.ravel(), field.ravel()], free=free, thickness=thickness,
                factors=(0., .001, .02, .1, .2), resolution=n, geometry=geometry,
                compatible_prescribed_rotations=False)


def load_history(ops, maps, inputs):
    refs = references(ops, inputs["thickness"])
    accepted = [np.zeros(5) for _ in ops]
    loads = []
    for target in inputs["steps"]:
        forces = np.zeros_like(target)
        for i, (indices, ref) in enumerate(zip(maps, refs, strict=True)):
            accepted[i], block, _ = ref.solve(target[indices], accepted[i])
            ref.commit_strains(block.strain)
            forces[indices] += block.ru
        applied = np.zeros_like(forces)
        applied[inputs["free"]] = forces[inputs["free"]]
        loads.append(applied)
    return loads


class Gallery(AcceptanceGuard):
    def __init__(self, ev, inputs, ops, maps, loads, factor, rotations):
        self.ev, self.variants = ev, dict(case=inputs["name"], geometry=inputs["geometry"],
            resolution=inputs["resolution"], thickness_mm=inputs["thickness"],
            factor=factor, rotations=rotations)
        self.factor, self.rotations, self.thickness = factor, rotations, inputs["thickness"]
        self.steps, self.loads, self.ops, self.maps = inputs["steps"], loads, ops, maps
        self.physical_free = np.asarray(inputs["free"], dtype=int)
        self.model = KM.Model()
        self.part = self.model.CreateModelPart("MITC4")
        for variable in (KM.DISPLACEMENT, KM.ROTATION, KM.REACTION, KM.REACTION_MOMENT,
                         KM.VOLUME_ACCELERATION):
            self.part.AddNodalSolutionStepVariable(variable)
        self.part.SetBufferSize(2)
        self.part.ProcessInfo[KM.DOMAIN_SIZE] = 3
        props = N.build_properties(self.part, thickness=self.thickness, density=7.85e-9)
        props.SetValue(variables()[0], N.FY*self.thickness)
        props.SetValue(STABILIZATION, factor)
        self.nodes = [self.part.CreateNewNode(i, *point) for i, point in enumerate(inputs["nodes"], 1)]
        for node in self.nodes:
            for dof, reaction in zip(DOFS, REACTIONS, strict=True):
                node.AddDof(dof, reaction)
        self.normal = np.arange(5, 6*len(self.nodes), 6)
        self.free = np.r_[self.physical_free, self.normal] if rotations == "free" else self.physical_free
        self.fixed = np.setdiff1d(np.arange(6*len(self.nodes)), self.free)
        for index in self.fixed:
            self.nodes[index//6].Fix(DOFS[index%6])
        self.elements = [self.part.CreateNewElement(EL_NAME, i, (cell+1).tolist(), props)
                         for i, cell in enumerate(inputs["cells"], 1)]
        self.conditions = [(self.part.CreateNewCondition("PointLoadCondition3D1N", 2*i-1, [i], props),
                            self.part.CreateNewCondition("PointMomentCondition3D1N", 2*i, [i], props))
                           for i in range(1, len(self.nodes)+1)]
        self.step = self.finalized = self.outputs = 0
        self.linear = task06b_newton.Skyline()
        self.scheme = SMA.StructuralMechanicsStaticScheme(KM.Parameters('{"projection_variables_list": []}'))
        self.criteria = task06b_newton.Criteria(1e-8, 1e-8)
        self.criteria.SetEchoLevel(0)
        self.builder = KM.ResidualBasedBlockBuilderAndSolver(self.linear)
        self.strategy = KM.ResidualBasedNewtonRaphsonStrategy(
            self.part, self.scheme, self.criteria, self.builder, 25, True, False, False)
        self.strategy.SetEchoLevel(0)
        self.strategy.Initialize()
        self.strategy.Check()
        self.compatible_prescriptions = inputs["compatible_prescribed_rotations"]
        area = sum(sum(element.weights) for element in ops)
        self.work_floor = 1e-8 * N.E * self.thickness * area
        self.scale = np.tile([1., 1., 1., np.sqrt(area), np.sqrt(area), np.sqrt(area)], len(self.nodes))
        self.previous_u = np.zeros(len(self.scale))
        self.previous_f = np.zeros_like(self.previous_u)
        self.previous_drill = np.zeros_like(self.previous_u)
        self.previous_energy = self.previous_plastic = self.previous_drill_energy = 0.
        self.physical_work_abs = self.drilling_work_abs = 0.
        self.previous_layer = np.zeros((len(ops), 4, N.POINTS, 5))
        self.previous_alpha = np.zeros((len(ops), 4, N.POINTS))
        self.compliance = np.linalg.inv(N.elastic_matrix())
        self.refs = references(ops, self.thickness)

    def target(self):
        return np.array([node.GetSolutionStepValue(v) for node in self.nodes for v in DOFS])

    def GetComputingModelPart(self):
        return self.part

    def KeepAdvancingSolutionLoop(self):
        return self.step < len(self.steps)

    def _AdvanceTime(self):
        self.step += 1
        self.part.CloneTimeStep(float(self.step))
        self.part.ProcessInfo[KM.STEP] = self.step
        return float(self.step)

    def InitializeSolutionStep(self):
        applied = self.loads[self.step-1]
        for (f_cond, m_cond), load in zip(self.conditions, applied.reshape(-1, 6), strict=True):
            f_cond.SetValue(SMA.POINT_LOAD, KM.Array3(load[:3].tolist()))
            m_cond.SetValue(SMA.POINT_MOMENT, KM.Array3(load[3:].tolist()))
        prescribed = self.steps[self.step-1].copy()
        if self.rotations != "free" and not self.compatible_prescriptions and self.variants["case"] != "S-C07":
            prescribed[self.normal] = 0.
        for index in self.fixed:
            self.nodes[index//6].SetSolutionStepValue(DOFS[index%6], float(prescribed[index]))
        self.ev.add("structural_solver_inputs", **self.variants, step=self.step, prescribed=prescribed,
                    free_components=self.free, applied_load_N_Nmm=applied)
        self.calls_before = self.linear.calls
        self.strategy.InitializeSolutionStep()
        self.strategy.Predict()

    def SolveSolutionStep(self):
        solved = False
        try:
            solved = self.strategy.SolveSolutionStep() if len(self.free) else True
            if solved is not True:
                raise UnacceptedStep("stock strategy did not converge")
            self.acceptance = validate(self.part, self.scheme, self.builder, self.criteria, self.strategy)
        except RuntimeError as err:
            reject(self.part)
            self.ev.add("structural_control_results", **self.variants, step=self.step,
                        status="REJECTED", accepted_finalizations=self.finalized,
                        outputs=self.outputs, reason=str(err))
            raise UnacceptedStep(str(err)) from err
        finally:
            if len(self.free):
                for it in self.criteria.iterations:
                    self.ev.add("global_newton_history", **self.variants, step=self.step,
                               iteration=it.number, residual_solver_l2=it.residual,
                               translation_increment=it.du, rotation_increment=it.dr,
                               criterion_converged=it.converged, solver_accepted=solved)
        self.trials = [unpack_trial(e.CalculateOnIntegrationPoints(variables()[1], self.part.ProcessInfo))
                       for e in self.elements]
        return True

    def integrate_trial(self, u):
        values = np.zeros((2, len(u)))
        matrices = np.zeros((2, len(u), len(u)))
        artificial_energy = 0.
        for op, idx, trial, ref in zip(self.ops, self.maps, self.trials, self.refs, strict=True):
            target = u[idx]
            physical = ref.assemble(target, trial["alpha"], True)
            energy, force, matrix = response(op, target, self.factor, thickness=self.thickness)
            artificial_energy += energy
            values[:, idx] += [physical.ru, force]
            matrices[:, idx[:, None], idx] += [physical.schur(), matrix]
        return values, matrices, artificial_energy

    def calculate_on_points(self, variable):
        return np.array([np.array(e.CalculateOnIntegrationPoints(variable, self.part.ProcessInfo))
                         for e in self.elements])

    def FinalizeSolutionStep(self):
        u = self.target()
        strains = np.array([trial["strains"] for trial in self.trials])
        stresses = np.array([trial["stresses"] for trial in self.trials])
        weights = np.array([op.weights for op in self.ops])
        forces, stiffnesses, drill_energy = self.integrate_trial(u)
        physical, drill = forces
        net = physical + drill - self.loads[self.step-1]
        reconstructed_norm = norm(net[self.free])
        guarded_norm = self.acceptance["free_residual_norm"]
        assert abs(reconstructed_norm - guarded_norm) <= 1e-7, (self.variants, reconstructed_norm, guarded_norm)
        self.strategy.FinalizeSolutionStep()
        self.finalized += 1
        np.testing.assert_array_equal(self.calculate_on_points(N.SECTION_STRAIN), strains)
        energy = float(np.sum(weights * self.calculate_on_points(N.ELASTIC_ENERGY)))
        plastic = float(np.sum(weights * self.calculate_on_points(N.PLASTIC_DISSIPATION)))
        for ref, strain in zip(self.refs, strains, strict=True):
            ref.commit_strains(strain)
        section_history = [[section.committed() for section in ref.sections] for ref in self.refs]
        layer = np.array([[data["layer_stress"] for data in row] for row in section_history])
        alpha = self.calculate_on_points(N.LAYER_ALPHA)
        np.testing.assert_allclose(alpha, [[data["alpha"] for data in row] for row in section_history], atol=2e-12)
        layer_delta = layer - self.previous_layer
        ds = np.einsum("...i,ij,...j->...", layer_delta, self.compliance, layer_delta)
        weights_t = N.simpson(N.POINTS, self.thickness)[1]
        be = .5 * float(np.einsum("ej,l,ejl->", weights, weights_t, ds))
        du = u-self.previous_u
        work_phys = float(.5*(physical+self.previous_f) @ du)
        work_drill = float(.5*(drill+self.previous_drill) @ du)
        backward_euler_error = float(physical @ du) - (
            energy-self.previous_energy + plastic-self.previous_plastic + be)
        assert abs(backward_euler_error) <= 1e-8 * max(1., abs(float(physical @ du)))
        assert abs(drill_energy-self.previous_drill_energy-work_drill) <= 1e-11
        self.drilling_work_abs += abs(work_drill)
        self.physical_work_abs += abs(work_phys)
        work_scale = max(self.physical_work_abs, self.work_floor)
        artificial_ratio = max(drill_energy, self.drilling_work_abs) / work_scale
        self.write_stiffness_check(u, stiffnesses)
        free_residual = self.acceptance["free_residual_norm"]
        max_ra = max(data[0] for data in self.acceptance["elements"].values())
        max_rho = max(data[3] for data in self.acceptance["elements"].values())
        reactions = np.array([node.GetSolutionStepValue(v) for node in self.nodes for v in REACTIONS])
        if len(self.free):
            np.testing.assert_allclose(reactions[self.fixed], net[self.fixed], atol=1e-6, rtol=5e-9)
        self.ev.add("structural_control_results", **self.variants, step=self.step, status="ACCEPTED",
                    actual_nodal_target=u, applied_load=self.loads[self.step-1], fixed_dofs=self.fixed,
                    physical_reaction=physical[self.fixed]-self.loads[self.step-1][self.fixed],
                    drilling_reaction=drill[self.fixed], native_reaction=reactions[self.fixed] if len(self.free) else None,
                    section_strains=strains, section_resultants=stresses, layer_alpha=alpha,
                    layer_plastic_active=(alpha-self.previous_alpha > 1e-14).astype(int),
                    max_layer_alpha=N.absmax(alpha),
                    scaled_target_difference_mm=norm((u-self.steps[self.step-1])*self.scale),
                    final_free_residual=free_residual, independently_reconstructed_free_residual=reconstructed_norm,
                    scaled_independent_free_residual=norm(net[self.free]/self.scale[self.free]),
                    max_enhanced_residual=max_ra, max_rho=max_rho,
                    free_dofs=len(self.free), physical_free_dofs=len(self.physical_free),
                    newton_iterations=self.linear.calls-self.calls_before,
                    accepted_finalizations=self.finalized, outputs=self.outputs+1)
        self.ev.add("structural_energy_histories", **self.variants, step=self.step,
                    physical_recoverable_Nmm=energy, physical_plastic_dissipation_Nmm=plastic,
                    physical_backward_euler_Nmm=be, physical_endpoint_balance_error_Nmm=backward_euler_error,
                    physical_trapezoid_work_Nmm=work_phys, physical_accumulated_absolute_work_Nmm=self.physical_work_abs,
                    artificial_energy_Nmm=drill_energy, artificial_incremental_work_Nmm=work_drill,
                    artificial_accumulated_absolute_work_Nmm=self.drilling_work_abs,
                    absolute_work_floor_Nmm=self.work_floor, physical_work_scale_Nmm=work_scale,
                    artificial_screen_ratio=artificial_ratio, **moment_force(drill))
        self.previous_u, self.previous_f, self.previous_drill = u, physical, drill
        self.previous_energy, self.previous_plastic, self.previous_drill_energy = energy, plastic, drill_energy
        self.previous_layer, self.previous_alpha = layer, alpha

    def write_stiffness_check(self, u, matrices):
        # Use the original reference physical target as the perturbation shape,
        # independently of the rotations and realized solution of this model.
        direction = self.steps[self.step-1].copy()
        direction[self.normal] = 0.
        direction /= norm(direction*self.scale)
        physical, kd = matrices
        krr = kd[np.ix_(self.normal, self.normal)]
        action = kd @ direction
        reference = float(direction @ physical @ direction)
        fixed = float(direction @ action)
        reduced = fixed
        if self.factor:
            reduced -= float(action[self.normal] @ np.linalg.solve(krr, action[self.normal]))
        threshold = 1e-10 * norm(physical/np.outer(self.scale, self.scale))
        constrained = self.rotations != "free"
        shift = abs((fixed if constrained else reduced)/reference) if abs(reference) > threshold else None
        active = (physical+kd)[np.ix_(self.free, self.free)] / np.outer(
            self.scale[self.free], self.scale[self.free])
        condition = np.linalg.cond(active) if len(self.free) else None
        self.ev.add("structural_stiffness_checks", **self.variants, step=self.step,
                    physical_mode_N_per_mm=reference, artificial_fixed_N_per_mm=fixed,
                    artificial_relaxed_N_per_mm=reduced, relative_shift=shift,
                    complete_restricted_scaled_condition=condition,
                    classification="RESOLVED" if shift is not None else "MECHANISM")
        if self.variants["case"] == "S-C06":
            energy = sum(response(op, u[idx], self.factor, thickness=self.thickness)[0]
                         for op, idx in zip(self.ops, self.maps, strict=True))
            self.ev.add("mesh_sensitivity", **self.variants, step=self.step, element_count=len(self.elements),
                        thickness_per_element_length=self.thickness / np.mean([o.length for o in self.ops]),
                        artificial_energy_Nmm=energy, physical_mode_N_per_mm=reference,
                        fixed_artificial_stiffness_N_per_mm=fixed, relaxed_artificial_stiffness_N_per_mm=reduced,
                        restricted_scaled_condition=condition, physical_relative_shift=shift)

    def OutputSolutionStep(self):
        self.outputs += 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--group", choices=("all", "gallery", "mesh"), default="all")
    args = parser.parse_args()
    ev, inputs = Evidence(), {}
    cases = []
    factors = (0., .001, .005, .02, .1, .2)
    if args.group in ("all", "gallery"):
        cases.extend((
            fixture("S-C01", "square", "E01", [], factors),
            fixture("S-C02", "square", "E02", [6, 12, 13], factors, (.5, 1.)),
            fixture("S-C03", "square", "P03", [6, 14, 19], factors, (.5, 1.)),
            fixture("S-C04", "square", "P05", [6, 14, 19], factors, (.5, 1.)),
            fixture("S-C05", "square", "P06", [14], factors, (.5, .75, 1., .995, .9)),
            fixture("S-C07", "square", "P06", [14], factors, (1.,), impose_drill=True),
        ))
    if args.group in ("all", "mesh"):
        cases.extend(mesh(n, distorted, h) for n in (2, 3, 4)
                     for distorted in (False, True) for h in (1., 2.))
    try:
        for case in cases:
            ops = [Operators(case["nodes"][cell]) for cell in case["cells"]]
            maps = element_maps(case["cells"])
            loads = load_history(ops, maps, case)
            key = f"{case['name']}/{case['geometry']}/{case['resolution']}/{case['thickness']}"
            inputs[key] = {k: v.tolist() if isinstance(v, np.ndarray) else v for k, v in case.items()}
            inputs[key].update(steps=[u.tolist() for u in case["steps"]], loads=[f.tolist() for f in loads])
            for factor in case["factors"]:
                for rotations in (("constrained", "free") if factor else ("constrained",)):
                    stage = Gallery(ev, case, ops, maps, loads, factor, rotations)
                    try:
                        stage.RunSolutionLoop()
                    except UnacceptedStep as failure:
                        assert stage.finalized == stage.outputs < stage.step
                        status = str(failure).splitlines()[0]
                    else:
                        assert stage.finalized == stage.outputs == len(case["steps"])
                        status = "accepted"
                    print(f"{key} factor={factor:g}, rotations={rotations}: {status}", flush=True)
    finally:
        ev.flush(args.out)
        write(args.out / "structural_inputs.json", inputs)


if __name__ == "__main__":
    main()
