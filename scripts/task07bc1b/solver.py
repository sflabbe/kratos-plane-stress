"""Replay archived solver controls through the guarded fixed-target element."""

import argparse
from pathlib import Path
from time import perf_counter

import KratosMultiphysics as KM
import numpy as np
import task06b_newton

from scripts.task07bb import native as N
from scripts.task07bb.portable import write
from scripts.task07bc1.campaign import Evidence, commit_comparison
from scripts.task07bc1.native_element import REACTIONS
from scripts.task07bc1.reference import norm
from scripts.task07bc1.solver_controls import CONTROLS, Fixture
from scripts.task07bc1b.acceptance import reject, validate
from scripts.task07bc1b.campaign import fingerprint
from scripts.task07bc1b.native import LocalElement, record_trial, unpack_trial
from scripts.taskc02.fail_fast import UnacceptedStep


class GuardedFixture(Fixture):
    def __init__(self, ev, case, observe=True, legacy=False):
        linear = task06b_newton.Skyline()
        super().__init__(ev, case, observe=observe, legacy=legacy, native_factory=LocalElement,
                         linear_solver=linear)
        self.linear = linear
        self.outputs = 0

    def InitializeSolutionStep(self):
        super().InitializeSolutionStep()
        self.before_history = fingerprint(self.native)
        self.before_alpha = self.native.state()["A1"]
        self.linear_calls_before = self.linear.calls

    def observations(self, entries, callbacks, solved):
        for it in entries:
            self.ev.add("global_newton_history", case=self.name, step=self.step, iteration=it.number,
                        residual_solver_l2=it.residual, translation_increment=it.du, rotation_increment=it.dr,
                        criterion_converged=it.converged, solver_accepted=solved)
        for sample in callbacks[self.offset:]:
            before, after = self.native.state(sample.before), self.native.state(sample.after)
            assert np.array_equal(after["A0"], before["A0"])
            assert np.array_equal(after["A1"], before["A1"])
            u = np.asarray(sample.assembled_displacement)
            updated = np.asarray(sample.updated_displacement)
            data = unpack_trial(sample.local_eas)
            row = dict(case=self.name, step=self.step, iteration=sample.number, nodal_target=u,
                       nodal_correction=updated-u, accepted_alpha=before["A1"], local_valid=data is not None)
            if data is not None:
                status = data["status"]
                record_trial(self.ev, self.name, "global_assembly", data, step=self.step, global_iteration=sample.number)
                try:
                    check = self.reference.assemble(u, data["alpha"], True)
                    ra = norm(check.ra)
                    branch = check.branches
                    spectra = [np.linalg.svd(N.scaled(c), compute_uv=False) for c in check.tangent]
                    section_rank = min(np.count_nonzero(s > s[0]*1e-10) for s in spectra)
                except RuntimeError as err:
                    ra, branch, section_rank = None, str(err), None
                row.update(trial_alpha=data["alpha"], local_residual=status[0], local_rho=status[3],
                           rank=int(status[7]), condition=status[8], min_scaled_h_sigma=status[18],
                           min_section_rank=section_rank, section_evaluations=int(status[5]),
                           max_scaled_section_strain=N.absmax(data["strains"]*N.SCALE),
                           independently_integrated_residual=ra, branches=branch,
                           local_corrections=int(status[4]))
            self.ev.add("strategy_eas_callbacks", **row)
        self.offset = len(callbacks)

    def SolveSolutionStep(self):
        start = perf_counter()
        solved = False
        try:
            if not self.free:
                # Exercise a prescribed-only path in which no solver assembly occurs.
                solved = True
            else:
                solved = self.strategy.SolveSolutionStep()
            entries = tuple(self.criteria.iterations)
            callbacks = self.scheme.callbacks if self.observe else ()
            self.observations(entries, callbacks, solved)
            if solved is not True:
                raise UnacceptedStep("stock strategy did not converge")
            self.acceptance = validate(self.part, self.scheme, self.builder, self.criteria, self.strategy)
            self.trial = self.native.trial()
            assert self.trial is not None
            self.current_u = self.native.target()
            self.alpha_star, self.equilibrated, _ = self.reference.solve(self.current_u, self.before_alpha)
            status = self.trial["status"]
            self.ev.add("acceptance_guard_checks", case=self.name, step=self.step, status="AUTHORIZED",
                        strategy_accepted=solved, final_free_residual=self.acceptance["free_residual_norm"],
                        free_dof_count=len(self.free), rho=status[3], previous_finalizations=self.finalized)
            record_trial(self.ev, self.name, "acceptance", self.trial, step=self.step)
        except RuntimeError as error:
            if self.observe and len(self.scheme.callbacks) != self.offset:
                self.observations(tuple(self.criteria.iterations), self.scheme.callbacks, solved)
            reject(self.part)
            unchanged = fingerprint(self.native) == self.before_history
            assert unchanged and self.native.trial() is None
            assert np.array_equal(self.before_alpha, self.native.state()["A1"])
            self.ev.add("acceptance_guard_checks", case=self.name, step=self.step, status="REJECTED",
                        strategy_accepted=solved, previous_finalizations=self.finalized, reason=str(error))
            self.ev.add("rejected_history_checks", case=self.name, step=self.step, status="PASS",
                        committed_unchanged=unchanged, accepted_alpha=self.before_alpha, output_count=self.outputs)
            self.ev.add("free_dof_solver_controls", case=self.name, step=self.step, status="REJECTED",
                        accepted_finalizations=self.finalized, outputs=self.outputs, reason=str(error),
                        linear_solve_calls=self.linear.calls, elapsed_seconds=perf_counter()-start)
            raise UnacceptedStep(f"{self.name}, step {self.step}: {error}") from error
        self.elapsed = perf_counter()-start
        self.newton = self.linear.calls-self.linear_calls_before
        return True

    def FinalizeSolutionStep(self):
        self.strategy.FinalizeSolutionStep()
        self.finalized += 1
        alpha = self.native.state()["A1"]
        np.testing.assert_array_equal(alpha, self.trial["alpha"])
        strain_error = N.absmax((self.trial["strains"]-self.equilibrated.strain)*N.SCALE)
        assert strain_error <= 5e-12
        if not self.legacy:
            assert commit_comparison(self.native, self.reference, self.equilibrated.strain, self.ev,
                                     self.name, f"step_{self.step}", self.alpha_star, finalize=False)
        self.design.commit_strains(self.design.ops.strain(self.target, self.design_alpha))
        rhs = -np.einsum("j,jik,ji->k", self.ops.weights, self.ops.B, self.trial["stresses"])
        if self.factor:
            rhs -= self.drill(self.current_u, self.equilibrated)[0]
        reactions = np.array([node.GetSolutionStepValue(v) for node in self.native.nodes for v in REACTIONS])
        target_error = N.absmax(self.target-self.current_u)
        self.ev.add("accepted_target_checks", case=self.name, step=self.step, actual_target=self.current_u,
                    target_error=target_error, alpha=alpha, reference_alpha=self.alpha_star,
                    section_strain=self.trial["strains"], scaled_strain_error=strain_error, status="PASS")
        status = self.trial["status"]
        self.ev.add("free_dof_solver_controls", case=self.name, step=self.step, status="ACCEPTED",
                    final_free_residual=self.acceptance["free_residual_norm"], accepted_finalizations=self.finalized,
                    free_dof_count=len(self.free), enhanced_residual=status[0], rho=status[3],
                    total_iterations=self.newton, linear_solve_calls=self.linear.calls,
                    elapsed_seconds=self.elapsed, section_strain_error=strain_error,
                    target_error=target_error, predicted_reactions=-rhs[self.fixed]-self.applied[self.fixed],
                    scheme_reactions=reactions[self.fixed])
        if not self.free:
            # The skipped strategy never computed reactions. Use the actual section
            # force assembled at the authorized prescribed configuration.
            self.ev.add("prescribed_only_checks", case=self.name, step=self.step, free_dofs=0,
                        nonlinear_assembly_skipped=True, residual=status[0], rho=status[3], alpha=alpha,
                        accepted_strain=self.native.section_strains(), reactions=-rhs,
                        layer_alpha=self.native.section_output(N.LAYER_ALPHA), status="PASS")

    def OutputSolutionStep(self):
        self.outputs += 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--case")
    args = parser.parse_args()
    ev = Evidence()
    first = CONTROLS[0]
    original = [case for case in CONTROLS if case[0] not in ("S04_default_drilling", "S05_fail_fast")]
    fail = CONTROLS[-1]
    controls = [*original, ("S01_plain", *first[1:]), ("S01_legacy_3D_layer", *first[1:]),
                ("prescribed_only", first[1], "P05", (), 0., 0., first[6], 1),
                ("S05_fail_fast_zero_drilling", *fail[1:4], 0., *fail[5:])]
    cases = [case for case in controls if args.case is None or case[0] == args.case]
    if not cases:
        parser.error(f"unknown case {args.case!r}")
    args.out.mkdir(parents=True, exist_ok=True)
    results = {}
    try:
        for case in cases:
            observe = case[0] not in ("S01_plain", "prescribed_only")
            stage = GuardedFixture(ev, case, observe, legacy=case[0] == "S01_legacy_3D_layer")
            try:
                stage.RunSolutionLoop()
            except UnacceptedStep as error:
                print(f"UNACCEPTED_STEP {error}", flush=True)
                status = "REJECTED"
            else:
                status = "ACCEPTED"
            results[stage.name] = dict(status=status, accepted_finalizations=stage.finalized, outputs=stage.outputs)
            print(f"{stage.name}: {results[stage.name]}", flush=True)
            if stage.name in ("S01_elastic", "S01_plain", "S01_legacy_3D_layer", "prescribed_only"):
                assert status == "ACCEPTED"
            if stage.name == "S05_fail_fast_zero_drilling":
                assert status == "REJECTED" and stage.finalized == stage.outputs == 0
    finally:
        if "accepted_layer_history_checks" in ev.tables:
            ev.tables["section_history_checks"] = ev.tables.pop("accepted_layer_history_checks")
        ev.flush(args.out)
        write(args.out/"solver_summary.json", results)


if __name__ == "__main__":
    main()
