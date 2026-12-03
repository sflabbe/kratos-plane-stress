"""Bounded free-DOF controls using the C02-C guard and installed Newton strategy."""

import argparse
from pathlib import Path

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import numpy as np
import task06b_newton
import task07bc1_trace

from scripts.task07bb import native as N
from scripts.task07bb.portable import write
from scripts.task07bc1.campaign import Evidence, commit_comparison
from scripts.task07bc1.drilling import rotation_amplitude
from scripts.task07bc1.fixtures import nodes, targets
from scripts.task07bc1.native_element import DOFS, NativeElement
from scripts.task07bc1.operators import Operators
from scripts.task07bc1.reference import (
    EQUILIBRIUM, Reference, coefficient, drilling, enhanced_scale, norm,
)
from scripts.taskc02.fail_fast import AcceptanceGuard, UnacceptedStep

# These are existing physical translation and bending DOFs; the normal
# rotations are prescribed. DOF index uses [ux, uy, uz, rx, ry, rz] per node.
CONTROLS = (
    ("S01_elastic", "square", "E03", (14,), 0., 0., 20, 1),
    ("S02_membrane_shear", "square", "P03", (6, 14, 19), 0., 0., 25, 1),
    ("S03_coupled_bending_shear", "distorted", "P05", (6, 14, 16, 19, 21), 0., 0., 25, 1),
    ("S03_subdivided", "distorted", "P05", (6, 14, 16, 19, 21), 0., 0., 25, 5),
    ("S03_regular_asymmetric", "square", "P05", (6, 14, 19), 0., 0., 25, 1),
    ("S04_default_drilling", "square", "P06", (6, 14, 16, 19, 21), None, .004, 25, 1),
    ("S05_fail_fast", "distorted", "P05", (6, 14, 16, 19, 21), None, .004, 1, 1),
)


class Fixture(AcceptanceGuard):
    def __init__(self, ev, case, observe=True, legacy=False, *,
                 native_factory=NativeElement, observed_scheme=task07bc1_trace.ObservedScheme,
                 linear_solver=None):
        name, geom, target, free, factor, amplitude, limit, subdivisions = case
        self.ev, self.name, self.free, self.factor = ev, name, list(free), factor
        self.observe, self.legacy = observe, legacy
        self.ops = Operators(nodes(geom))
        self.native = native_factory(nodes(geom), factor, initialize=False, legacy=legacy)
        self.part = self.native.part
        self.fixed = sorted(set(range(24)) - set(free))
        self.reference = Reference(self.ops)
        self.design = Reference(self.ops)
        prefix, trial = targets(self.ops, target)
        trial = trial + rotation_amplitude(self.ops, amplitude)
        start = prefix[-1] if prefix else np.zeros(24)
        self.steps = [*prefix, *(start + (trial-start)*fraction for fraction in
                                 np.linspace(1/subdivisions, 1, subdivisions))]
        for index in self.fixed:
            self.native.nodes[index//6].Fix(DOFS[index%6])
        self.loads = []
        for i in range(1, 5):
            force = self.part.CreateNewCondition("PointLoadCondition3D1N", i, [i], self.native.props)
            moment = self.part.CreateNewCondition("PointMomentCondition3D1N", 4+i, [i], self.native.props)
            self.loads.append((force, moment))

        self.step = 0
        self.finalized = 0
        self.design_alpha = np.zeros(5)
        self.offset = 0
        scheme = observed_scheme if observe else SMA.StructuralMechanicsStaticScheme
        self.scheme = scheme(KM.Parameters('{"projection_variables_list": []}'))
        self.criteria = task06b_newton.Criteria(1e-8, 1e-8)
        self.criteria.SetEchoLevel(0)
        self.builder = KM.ResidualBasedBlockBuilderAndSolver(
            KM.SkylineLUFactorizationSolver() if linear_solver is None else linear_solver)
        self.strategy = KM.ResidualBasedNewtonRaphsonStrategy(
            self.part, self.scheme, self.criteria, self.builder, limit, True, False, False)
        self.strategy.SetEchoLevel(0)
        self.strategy.Initialize()
        self.strategy.Check()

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
        self.target = self.steps[self.step-1]
        self.design_alpha, data, _ = self.design.solve(self.target, self.design_alpha)
        exact = data.ru + self.drill(self.target, data)[0]
        if self.legacy:
            # Only transverse displacement is free in the elastic legacy check.
            # The legacy elastic shear block is 5Gh/6. Simpson samples of the
            # native parabolic map add the known 4/(N-1)^4 factor.
            exact = exact / (1 + 4/(N.POINTS-1)**4)
        self.applied = np.zeros(24)
        self.applied[self.free] = exact[self.free]
        for i, (force, moment) in enumerate(self.loads):
            v = self.applied[6*i:6*i+6]
            force.SetValue(SMA.POINT_LOAD, KM.Array3(v[:3].tolist()))
            moment.SetValue(SMA.POINT_MOMENT, KM.Array3(v[3:].tolist()))
        prescribed = self.native.target()
        prescribed[self.fixed] = self.target[self.fixed]
        self.native.set_target(prescribed)
        self.ev.add("solver_inputs", case=self.name, step=self.step, free_dofs=self.free,
                    nodal_target=self.target, prescribed_components=self.fixed,
                    load_vector=self.applied, starting_target=prescribed, drilling_factor=self.factor)
        self.strategy.InitializeSolutionStep()
        self.strategy.Predict()

    def drill(self, u, blocks):
        return drilling(self.ops, u, coefficient(self.ops, blocks.tangent,
                                                 .1 if self.factor is None else self.factor))

    def SolveSolutionStep(self):
        error = None
        try:
            ok = bool(self.strategy.SolveSolutionStep())
        except RuntimeError as failure:
            error, ok = str(failure), False
        callbacks = self.scheme.callbacks if self.observe else []
        entries = self.criteria.iterations
        for it in entries:
            self.ev.add("global_newton_history", case=self.name, step=self.step,
                        iteration=it.number, residual_solver_l2=it.residual,
                        translation_increment=it.du, rotation_increment=it.dr,
                        criterion_converged=it.converged, solver_accepted=ok)
        for sample in callbacks[self.offset:]:
            before, after = self.native.state(sample.before), self.native.state(sample.after)
            u = np.asarray(sample.updated_displacement)
            local = self.ops.rotation @ u
            du = local - before["U0"]
            formula = before["A0"] + before["Hinv"] @ (before["res"] - before["L"] @ du)
            assembled = self.ops.rotation @ np.asarray(sample.assembled_displacement)
            step_correction = local - assembled
            prescribed_drift = assembled - before["U0"]
            res_assembled = self.reference.assemble(np.asarray(sample.assembled_displacement),
                                                    before["A0"]).ra
            try:
                residual_after = norm(self.reference.assemble(u, after["A0"]).ra)
            except RuntimeError:
                if error is None:
                    raise
                residual_after = None
            self.ev.add("strategy_eas_callbacks", case=self.name, step=self.step,
                        iteration=sample.number, callback_alpha_before=before["A0"],
                        callback_alpha_after=after["A0"], stored_u_before=before["U0"],
                        u_at_assembly=assembled, actual_updated_u=local, correction_used=du,
                        actual_newton_correction=step_correction,
                        assembly_displacement_offset=prescribed_drift,
                        residual_cache_agreement=norm(before["res"]+res_assembled),
                        cached_residual_before=norm(before["res"]),
                        independently_evaluated_residual_after=residual_after,
                        formula_error=norm(after["A0"]-formula),
                        formula_scaled_error=norm(after["A0"]-formula)/max(norm(formula), 1.))
        self.offset = len(callbacks)
        self.current_u = self.native.target()
        self.before_finalize = self.native.state()
        if error is not None:
            self.ev.add("free_dof_solver_controls", case=self.name, step=self.step,
                        solver_accepted=False, free_dof_count=len(self.free), free_dofs=self.free,
                        accepted_finalizations=self.finalized, guarded_failure=True,
                        total_iterations=len(callbacks), alpha=self.before_finalize["A0"],
                        realized_nodal_target=self.current_u,
                        diagnostic_status="NATIVE_SOLVE_EXCEPTION",
                        reason=error)
            print(f"{self.name}, step {self.step}, solver exception:\n{error}", flush=True)
            return False

        self.actual = self.reference.assemble(self.current_u, self.before_finalize["A0"], True)
        self.alpha_star, self.equilibrated, _ = self.reference.solve(self.current_u)
        self.actual_drill, _ = self.drill(self.current_u, self.actual)
        self.newton = sum(1 for it in entries if it.number > 0)
        self.ok = ok
        if not ok:
            self.record()
        print(f"{self.name}, step {self.step}, solver accepted={ok}, "
              f"enhanced scaled residual={norm(self.actual.ra)/enhanced_scale(self.ops):.8e}", flush=True)
        return ok

    def FinalizeSolutionStep(self):
        self.strategy.FinalizeSolutionStep()
        self.finalized += 1
        self.design.commit_strains(self.design.ops.strain(self.target, self.design_alpha))
        if not self.legacy:
            commit_comparison(self.native, self.reference, self.actual.strain, self.ev,
                              self.name, f"strategy_step_{self.step}", self.alpha_star, finalize=False)

    def OutputSolutionStep(self):
        self.record()

    def record(self):
        actual = self.actual
        net = (actual.ru+self.actual_drill-self.applied)[self.free]
        condensed = (actual.condensed_force()+self.actual_drill-self.applied)[self.free]
        if self.ok and not self.legacy:
            post = self.native.state()
            committed = self.native.section_strains()
            alpha_error = norm(post["A1"]-self.before_finalize["A0"])
            stored_strain_error = N.absmax(committed-actual.strain)
            equilibrium_commit_error = N.absmax(committed-self.equilibrated.strain)
            layer_alpha = self.native.section_output(N.LAYER_ALPHA)
        else:
            alpha_error = stored_strain_error = equilibrium_commit_error = layer_alpha = None
        observed_enhanced = norm(self.before_finalize["res"]) if self.legacy else norm(actual.ra)
        residual = observed_enhanced/enhanced_scale(self.ops)
        self.ev.add("free_dof_solver_controls", case=self.name, step=self.step,
                    solver_accepted=self.ok, free_dof_count=len(self.free), free_dofs=self.free,
                    accepted_finalizations=self.finalized, guarded_failure=not self.ok,
                    total_iterations=self.newton, alpha=self.before_finalize["A0"],
                    equilibrium_alpha=self.alpha_star, enhanced_residual=observed_enhanced,
                    scaled_enhanced_residual=residual, enhanced_equilibrium_pass=residual <= EQUILIBRIUM,
                    scaled_nodal_residual=norm(net/self.ops.scale[self.free]),
                    scaled_condensed_residual=norm(condensed/self.ops.scale[self.free]),
                    max_free_force_N=max((abs(r) for r, idx in zip(net, self.free, strict=True)
                                         if idx % 6 < 3), default=0.),
                    max_free_moment_Nmm=max((abs(r) for r, idx in zip(net, self.free, strict=True)
                                             if idx % 6 >= 3), default=0.),
                    drilling_strain=self.ops.drill@self.current_u,
                    drilling_force_scaled=norm(self.actual_drill/self.ops.scale),
                    alpha_commit_difference=alpha_error, actual_strain_commit_difference=stored_strain_error,
                    equilibrated_strain_commit_difference=equilibrium_commit_error,
                    accepted_layer_alpha=layer_alpha, realized_nodal_target=self.current_u)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--case", help="Run one independent control by name")
    args = parser.parse_args()
    ev = Evidence()
    results = {}
    try:
        elastic = CONTROLS[0]
        extra = (("S01_plain", *elastic[1:]), ("S01_legacy", *elastic[1:]))
        controls = [case for case in (*CONTROLS, *extra) if args.case is None or case[0] == args.case]
        if not controls:
            parser.error(f"unknown case {args.case!r}")
        for case in controls:
            stage = Fixture(ev, case, observe=case[0] != "S01_plain", legacy=case[0] == "S01_legacy")
            try:
                stage.RunSolutionLoop()
            except UnacceptedStep as failure:
                print(f"{stage.name}: UNACCEPTED_STEP {failure}", flush=True)
                results[stage.name] = {"status": "UNACCEPTED_STEP", "finalizations": stage.finalized}
            else:
                results[stage.name] = {"status": "ACCEPTED", "finalizations": stage.finalized}
    finally:
        if "accepted_layer_history_checks" in ev.tables:
            ev.tables["strategy_accepted_layer_history_checks"] = ev.tables.pop("accepted_layer_history_checks")
        ev.flush(args.out)
        write(args.out / "solver_campaign_summary.json", results)


if __name__ == "__main__":
    main()
