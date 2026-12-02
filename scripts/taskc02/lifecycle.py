"""Native failed-target reproductions around the standard and fail-fast loops."""
import json
from pathlib import Path
import sys

import numpy as np

from scripts.task06b.observe import committed_layers, different_scalar_fields, vector_field
from scripts.taskc01b.campaign import json_file
from scripts.taskc02.fail_fast import AcceptanceGuard, KM, UnacceptedStep
from scripts.taskc02.native import native
from scripts.taskc02.oracle import maxabs
from scripts.taskc02.stage import ObservedStage


class FinalizeMarker(KM.Process):
    def __init__(self, stage):
        super().__init__()
        self.stage = stage

    def ExecuteFinalizeSolutionStep(self):
        self.stage.event("process_ExecuteFinalizeSolutionStep")


class OutputMarker(KM.OutputProcess):
    def __init__(self, stage):
        super().__init__()
        self.stage = stage

    def IsOutputStep(self):
        return True

    def PrintOutput(self):
        self.stage.attempts[-1]["output_written"] = True
        self.stage.event("output_PrintOutput")


class Lifecycle(ObservedStage):
    def __init__(self):
        self.case = json.loads(Path("Case.json").read_text())
        self.trace, self.attempts, self.accepted = [], [], []
        self.finalize_marker, self.output_marker = FinalizeMarker(self), OutputMarker(self)
        super().__init__()

    def _GetListOfProcesses(self):
        return [*super()._GetListOfProcesses(), self.finalize_marker]

    def _GetListOfOutputProcesses(self):
        return [*super()._GetListOfOutputProcesses(), self.output_marker]

    def Initialize(self):
        super().Initialize()
        self.pairs = list(self.contact_pairs(self.case))
        self.upper = [self.node_ids[i] for i in self.case["upper_nodes"]]
        self.center = self.node_ids[self.case["center"]]

    def event(self, event):
        self.trace.append(dict(step=self.part.ProcessInfo[KM.STEP],
                               time=self.part.ProcessInfo[KM.TIME], event=event))

    def InitializeSolutionStep(self):
        self.event("InitializeSolutionStep_enter")
        previous = self.state()
        self.material_before = self.material()
        self.friction_before = self.friction(previous)
        if self.part.ProcessInfo[KM.STEP] == self.case["fail_step"]:
            self._GetSolver()._GetSolutionStrategy().SetMaxIterationNumber(1)
            self.event("native_maximum_iterations_set_to_one")
        super().InitializeSolutionStep()
        self.event("InitializeSolutionStep_return")

    def material(self):
        if not self.case["accepts_plastic"]:
            return {}
        law = "P" if self.case["law"] == "PlaneStressJ2ProjectedLaw" else "C"
        data = {key: [] for key in ("alpha", "dissipation", "plastic_strain", "stress", "strain")}
        for element in self.part.GetSubModelPart("Slave").Elements:
            txt = native.element_snapshot(element).decode()
            layers = list(committed_layers(txt, law, 5, 4))
            active = txt.split('"ConstitutiveLawVector"\n')[1].split('"ConstitutiveLaws"\n')[1:5]
            for block, (eps, stress, alpha, dissipation) in zip(active, layers, strict=True):
                plastic = (vector_field(block, "CommittedPlasticStrainTensor", 4) if law == "P"
                           else different_scalar_fields(block, "CommittedPlasticStrain", 4))
                for key, values in zip(data, (alpha, dissipation, plastic.ravel(), stress.ravel(), eps.ravel())):
                    data[key].extend(values.tolist() if hasattr(values, "tolist") else values)
        assert len(data["alpha"]) == 80 and len(data["plastic_strain"]) == 320, self.case["law"]
        return data

    def friction(self, state):
        if not self.case["enable_friction"]:
            return {}
        observed, reference, proposed, active_points = [], [], [], 0
        for _, ids, ref in self.pairs:
            active_points += np.count_nonzero(ref.evaluate(state[ids], tangent=False)["branch"])
        try:
            for x, y, z in ((.016, -.011, -.062), (-.015, .026, -.074)):
                probe = np.zeros_like(state)
                probe[self.upper, :3] = [x, y, z]
                self.set_state_temporarily(probe)
                for c, ids, ref in self.pairs:
                    if not len(ref.w):
                        continue
                    # The condition RHS exposes the tangential reaction of the committed state.
                    n = len(ref.slave)
                    observed.extend(self.contact_rhs(c).reshape(-1, 6)[:n, :2].ravel().tolist())
                    reference.extend(ref.evaluate(probe[ids], tangent=False)["rhs"].reshape(-1, 6)[:n, :2].ravel().tolist())
                    previous_slip = ref.slip
                    ref.slip = ref.evaluate(state[ids], tangent=False)["next"]
                    proposed.extend(ref.evaluate(probe[ids], tangent=False)["rhs"].reshape(-1, 6)[:n, :2].ravel().tolist())
                    ref.slip = previous_slip
        finally:
            self.set_state_temporarily(state)
        return dict(native_probe=observed, committed_oracle_probe=reference, predicted_if_finalized=proposed,
                    oracle_max_error=maxabs(np.asarray(observed)-reference), active_points_at_trial=int(active_points))

    def SolveSolutionStep(self):
        calls = self.skyline.calls
        self.event("SolveSolutionStep_enter")
        result = super().SolveSolutionStep()
        self.event("SolveSolutionStep_return")
        state = self.state()
        data = self.solve_details(result, calls)
        data.update(target=self.case["steps"][data["step"]-1], center_trial_mm=state[self.center, 2])
        self.attempts.append(dict(solve=data, finalized=False, output_written=False,
            state_after_solve=state.tolist(), material_before=self.material_before,
            material_after_solve=self.material(), friction_before=self.friction_before,
            friction_after_solve=self.friction(state)))
        return result

    def FinalizeSolutionStep(self):
        self.event("stage_FinalizeSolutionStep_enter")
        super().FinalizeSolutionStep()
        self.event("stage_FinalizeSolutionStep_return")
        state = self.state()
        for _, ids, ref in self.pairs:
            ref.evaluate(state[ids], commit=True, tangent=False)
        item = self.attempts[-1]
        item.update(finalized=True, material_after_finalize=self.material(), friction_after_finalize=self.friction(state))
        if item["solve"]["actual_solver_status"] is True:
            self.accepted.append(dict(solve=item["solve"], state=state.tolist(), reactions=self.reactions().tolist(),
                                      material=item["material_after_finalize"], friction=item["friction_after_finalize"]))

    def OutputSolutionStep(self):
        self.event("stage_OutputSolutionStep")
        super().OutputSolutionStep()


class GuardedLifecycle(AcceptanceGuard, Lifecycle):
    pass


class OwnershipLifecycle(Lifecycle):
    """Run an isolated commit of each subsystem after an accepted structural prefix."""
    def Finalize(self):
        state = self.state()
        material_before = self.material()
        contact_before = self.friction(state)["native_probe"]
        contact_target = state.copy()
        contact_target[self.upper, 0] += .075
        contact_target[self.upper, 1] -= .055
        self.set_state_temporarily(contact_target)
        for condition, ids, ref in self.pairs:
            native.finalize_condition(condition, self.part.ProcessInfo)
            ref.evaluate(contact_target[ids], commit=True, tangent=False)
        contact_after = self.friction(contact_target)["native_probe"]
        material_after_contact = self.material()

        material_target = state.copy()
        material_target[self.upper, 0] += .0013*self.locations[self.upper, 0]
        self.set_state_temporarily(material_target)
        upper = self.part.GetSubModelPart("Slave")
        if upper.NumberOfConditions():
            raise RuntimeError("The material-only ModelPart must contain no contact conditions")
        scheme = self._GetSolver()._GetScheme()
        scheme.FinalizeSolutionStep(upper, KM.CompressedMatrix(), KM.Vector(), KM.Vector())
        material_after = self.material()
        contact_after_material = self.friction(material_target)["native_probe"]
        self.set_state_temporarily(state)
        material_drift = maxabs(np.asarray(material_after_contact["alpha"])-material_before["alpha"])
        contact_commit = maxabs(np.asarray(contact_after)-contact_before)
        contact_drift = maxabs(np.asarray(contact_after_material)-contact_after)
        material_commit = maxabs(np.asarray(material_after["alpha"])-material_after_contact["alpha"])
        self.isolation = [
            dict(owner="contact-only commit with projected J2 shell", state_observation="direct material, indirect contact",
                 contact_probe_change_N=contact_commit, material_alpha_change=material_drift,
                 status="PASS" if (material_after_contact == material_before and contact_commit > 1e-3) else "FAIL"),
            dict(owner="shell-only commit in Slave submodel part", state_observation="direct material, indirect contact",
                 contact_probe_change_N=contact_drift, material_alpha_change=material_commit,
                 status="PASS" if contact_drift < 1e-5 and material_commit > 1e-7 else "FAIL"),
        ]
        super().Finalize()


def status_control(path):
    class Model:
        class ProcessInfo:
            def __class_getitem__(cls, variable):
                return 1

    class Guard(AcceptanceGuard):
        def __init__(self, value):
            self.value = value
            self.time = 0.
            self.calls = []

        def KeepAdvancingSolutionLoop(self):
            return self.time == 0.

        def _AdvanceTime(self):
            return 1.

        def InitializeSolutionStep(self):
            self.calls.append("initialize")

        def SolveSolutionStep(self):
            self.calls.append("solve")
            return self.value

        def GetComputingModelPart(self):
            return Model()

        def FinalizeSolutionStep(self):
            self.calls.append("finalize")

        def OutputSolutionStep(self):
            self.calls.append("output")
    rows = []
    for v in (None, 0, 1, "converged", False):
        guard = Guard(v)
        caught = False
        try:
            guard.RunSolutionLoop()
        except UnacceptedStep:
            caught = True
        rows.append(dict(case=f"explicit_status_{v!r}", status_source="synthetic guard API control",
                         captured_calls=guard.calls, status="PASS" if caught and guard.calls == ["initialize", "solve"] else "FAIL"))
    json_file(path, rows)


def main(mode, output):
    if mode == "status_control":
        status_control(output)
        return 0
    stage = {"guarded": GuardedLifecycle, "standard": Lifecycle, "ownership": OwnershipLifecycle}[mode]()
    termination = "runtime_exception"
    exit_status = 1
    try:
        stage.Run()
        termination = "completed"
        exit_status = 0
    except UnacceptedStep as failure:
        stage.event("guard_rejected_before_finalize")
        termination = "unaccepted_step"
        print(f"UNACCEPTED_STEP {failure}", file=sys.stderr, flush=True)
        exit_status = 2
    finally:
        json_file(output, dict(termination=termination, trace=stage.trace, attempts=stage.attempts,
                               accepted=stage.accepted, isolated_commits=getattr(stage, "isolation", [])))
    if mode == "ownership" and any(r["status"] != "PASS" for r in stage.isolation):
        return 1
    return exit_status


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1], Path(sys.argv[2])))
