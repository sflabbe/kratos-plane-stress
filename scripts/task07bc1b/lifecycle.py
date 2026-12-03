"""Verify assembly order, state identity, and pre-finalization rejection."""

import argparse
from pathlib import Path

import KratosMultiphysics as KM
import numpy as np

from scripts.task07bb import native as N
from scripts.task07bb.serialization import serialize
from scripts.task07bc1.campaign import Evidence
from scripts.task07bc1.fixtures import nodes, targets
from scripts.task07bc1.native_element import DOFS, REACTIONS, STABILIZATION, NativeElement, trace
from scripts.task07bc1.operators import Operators
from scripts.task07bc1b.acceptance import variables
from scripts.task07bc1b.campaign import fingerprint
from scripts.task07bc1b.native import LocalElement
from scripts.task07bc1b.solver import GuardedFixture
from scripts.taskc02.fail_fast import UnacceptedStep


def failure(action, message):
    try:
        action()
    except RuntimeError as err:
        assert message in str(err), str(err)
        return str(err)
    raise AssertionError(f"Expected {message}")


def order(ev, stabilization=0.0, configuration_error="STABILIZATION_FACTOR"):
    xy = nodes("distorted")
    ops = Operators(xy)
    native = LocalElement(xy, stabilization)
    _, a = targets(ops, "P05")
    _, b = targets(ops, "P04")
    native.begin()
    native.set_target(a)
    k_a, r_a = native.system()
    snapshot = native.trial()
    before = fingerprint(native)
    alpha = native.state()["A1"]
    checks = [
        ("combined_repeat", native.system, (k_a, r_a)),
        ("lhs_then_rhs", lambda: (native.lhs(), native.rhs()), (k_a, r_a)),
        ("rhs_then_lhs", lambda: (native.rhs(), native.lhs()), (r_a, k_a)),
        ("lhs_only", lambda: (native.lhs(),), (k_a,)),
        ("rhs_only", lambda: (native.rhs(),), (r_a,)),
    ]
    for label, call, expected in checks:
        observed = call()
        for expected_array, actual_array in zip(expected, observed, strict=True):
            np.testing.assert_array_equal(expected_array, actual_array)
        np.testing.assert_array_equal(native.trial()["alpha"], snapshot["alpha"])
        ev.add("assembly_order_checks", route=label, status="PASS",
               residual=native.trial()["status"][0])

    native.set_target(b)
    assert native.trial() is None
    k_b, r_b = native.system()
    for label, u, expected in (("B_then_A", a, (k_a, r_a)), ("A_then_B", b, (k_b, r_b))):
        native.set_target(u)
        for actual, ref in zip(native.system(), expected, strict=True):
            np.testing.assert_array_equal(actual, ref)
        ev.add("assembly_order_checks", route=label, status="PASS", residual=native.trial()["status"][0])
    assert fingerprint(native) == before
    np.testing.assert_array_equal(native.state()["A1"], alpha)

    native.set_target(a)
    native.system()
    native.authorize()
    shifted = a.copy()
    shifted[0] = np.nextafter(a[0], float("inf"))
    native.set_target(shifted)
    assert native.trial() is None
    reason = failure(native.finalize, "actual target")
    ev.add("cache_identity_checks", check="one representable increment", status="PASS",
           coordinate_delta=shifted[0]-a[0], reason=reason)
    native.set_target(a)
    native.system()
    native.update()
    assert fingerprint(native) == before
    native.authorize()
    native.finalize()
    accepted_history = fingerprint(native)
    assert accepted_history != before and native.trial() is None
    native.begin()
    native.system()
    accepted_trial = native.trial()
    assert accepted_trial["status"][11] == snapshot["status"][11]+1
    ev.add("cache_identity_checks", check="new generation at identical target", status="PASS",
           old_generation=int(snapshot["status"][11]), new_generation=int(accepted_trial["status"][11]),
           old_step=int(snapshot["status"][10]), new_step=int(accepted_trial["status"][10]))

    native.props.SetValue(STABILIZATION, .2 if stabilization == .1 else .1)
    reason = failure(native.trial, configuration_error)
    native.props.SetValue(STABILIZATION, stabilization)
    assert native.trial() is None
    ev.add("cache_identity_checks", check="configuration change", status="PASS", reason=reason)
    native.system()
    invalid = a.copy()
    invalid[1] = float("nan")
    native.set_target(invalid)
    reason = failure(native.system, "nonfinite nodal target")
    native.set_target(a)
    assert native.trial() is None
    fresh_rhs = native.rhs()
    assert fingerprint(native) == accepted_history
    control = LocalElement(xy, stabilization)
    control.begin()
    control.set_target(a)
    control.authorize()
    control.finalize()
    control.begin()
    np.testing.assert_array_equal(fresh_rhs, control.rhs())
    ev.add("assembly_order_checks", route="failed_then_valid_reconstructed_probe",
           status="PASS", residual=native.trial()["status"][0])
    ev.add("local_failure_injection_checks", point="before the local solve", status="PASS", reason=reason)
    ev.add("rejected_history_checks", case="nonfinite_target", status="PASS", committed_unchanged=True)


def scope(ev, out):
    for label, xy, factor, expected in (
        ("nonzero_drilling", nodes("square"), .1, "STABILIZATION_FACTOR"),
        ("implicit_drilling", nodes("square"), None, "STABILIZATION_FACTOR"),
        ("nonconvex", np.array([[0, 0, 0], [20, 0, 0], [1, 1, 0], [0, 20, 0]]), 0., "convex planar"),
        ("warped", nodes("square") + [[0, 0, 1], [0, 0, 0], [0, 0, 0], [0, 0, 0]], 0., "convex planar"),
    ):
        native = LocalElement(xy, factor, initialize=False)
        reason = failure(lambda: trace.initialize(native.element, native.info), expected)
        ev.add("activation_scope_checks", case=label, status="REJECTED_AS_EXPECTED", reason=reason)

    stock = NativeElement(nodes("square"), 0., legacy=True, initialize=False)
    stock.props.SetValue(variables()[0], N.FY*N.THICKNESS)
    reason = failure(lambda: trace.initialize(stock.element, stock.info), "layer PlaneStressJ2Projected5DLaw")
    ev.add("activation_scope_checks", case="archived S01_legacy effective layer",
           status="REJECTED_AS_EXPECTED", reason=reason)

    for active in (False, True):
        native = NativeElement(nodes("square"), 0., initialize=False)
        if active:
            native.props.SetValue(variables()[0], N.FY*N.THICKNESS)
        element = native.part.CreateNewElement("MITCThickShellCorotationalElement3D4N", 2,
                                               [1, 2, 3, 4], native.props)
        if active:
            reason = failure(lambda: trace.initialize(element, native.info), "only with linear kinematics")
        else:
            trace.initialize(element, native.info)
            trace.begin_step(element, native.info)
            lhs, rhs = KM.Matrix(), KM.Vector()
            element.CalculateLocalSystem(lhs, rhs, native.info)
            assert np.isfinite(np.asarray(lhs)).all() and np.count_nonzero(np.asarray(rhs)) == 0
            reason = ""
        ev.add("activation_scope_checks", case="corotational", activation=active, status="PASS", reason=reason)

    native = LocalElement(nodes("square"))
    native.begin()
    _, u = targets(Operators(nodes("square")), "P05")
    native.set_target(u)
    native.authorize()
    native.finalize()
    assert np.count_nonzero(native.state()["A1"]) > 0
    # Kratos loads the Properties prototype before the owning element. Save an
    # initialized prototype as in the section serializer control.
    prototype = N.NativeSection(density=7.85e-9)
    native.props.SetValue(KM.CONSTITUTIVE_LAW, prototype.law)
    archive = out/"experimental_initialized_element"
    serialize(native.part, archive)
    restored = KM.Model()
    restored_part = restored.CreateModelPart("MITC4")
    reason = failure(lambda: KM.Serializer(str(archive)).Load("ModelPart", restored_part),
                     "does not support structural restart")
    ev.add("serialization_scope_checks", check="initialized element load", status="REJECTED_AS_EXPECTED",
           accepted_alpha=native.state()["A1"], reason=reason)


class MultiElementFixture(GuardedFixture):
    def __init__(self, ev, stabilization=0.0):
        super().__init__(ev, ("two_elements", "square", "P05", (), stabilization, 0., 20, 1), observe=False)
        self.steps.append(self.steps[-1].copy())
        # A separate parent property permits a failure on the second element.
        original = self.native.props
        self.extra_props = self.part.CreateNewProperties(3)
        for variable in (KM.THICKNESS, KM.DENSITY):
            self.extra_props.SetValue(variable, original.GetValue(variable))
        self.extra_props.AddSubProperties(original.GetSubProperties(2))
        # Use the registered prototype to avoid an owning-value conversion of the law.
        self.extra_props.SetValue(KM.CONSTITUTIVE_LAW,
            KM.KratosGlobals.GetConstitutiveLaw(N.SECTION_NAME).Clone())
        self.extra_props.SetValue(variables()[0], N.FY*N.THICKNESS)
        self.extra_props.SetValue(STABILIZATION, stabilization)
        for i, point in enumerate(nodes("square") + (30, 0, 0), 5):
            node = self.part.CreateNewNode(i, *point)
            for dof, reaction in zip(DOFS, REACTIONS, strict=True):
                node.AddDof(dof, reaction)
                node.Fix(dof)
        self.extra = self.part.CreateNewElement("MITCThickShellElement3D4N", 2, [5, 6, 7, 8],
                                                self.extra_props)
        trace.initialize(self.extra, self.part.ProcessInfo)
        self.process_finalizations = 0

    def InitializeSolutionStep(self):
        super().InitializeSolutionStep()
        for i in range(24):
            self.part.GetNode(5+i//6).SetSolutionStepValue(DOFS[i%6], float(self.target[i]))
        if self.step == 2:
            self.native.system()
            assert self.native.trial() is not None
            self.extra_props.SetValue(STABILIZATION, .2 if self.factor == .1 else .1)

    def FinalizeSolutionStep(self):
        self.strategy.FinalizeSolutionStep()
        self.finalized += 1
        for element in (self.native.element, self.extra):
            alpha = element.CalculateOnIntegrationPoints(N.LAYER_ALPHA, self.part.ProcessInfo)
            assert max(max(point) for point in alpha) > 0.0
        self.process_finalizations += 1


def aggregation(ev, stabilization=0.0):
    stage = MultiElementFixture(ev, stabilization)
    try:
        stage.RunSolutionLoop()
    except UnacceptedStep as error:
        assert "element 2" in str(error) and stage.step == 2
        assert stage.finalized == stage.outputs == stage.process_finalizations == 1
        assert fingerprint(stage.native) == stage.before_history
        assert stage.native.trial() is None
        ev.add("multi_element_acceptance_checks", status="PASS", elements=2, valid_element=1, invalid_element=2,
               step=2, prior_accepted_steps=1, rejected_step_element_finalizations=0,
               rejected_step_section_finalizations=0, rejected_step_process_finalizations=0,
               rejected_step_outputs=0, committed_serialization_sha256=stage.before_history, reason=str(error))
        ev.add("local_failure_injection_checks", point="final pre-finalization check", status="PASS", reason=str(error))
    else:
        raise AssertionError("Invalid element reached accepted-step finalization")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    ev = Evidence()
    try:
        order(ev)
        scope(ev, args.out)
        aggregation(ev)
        print("Assembly order, scope, serialization and multi-element rejection checks passed", flush=True)
    finally:
        ev.flush(args.out)


if __name__ == "__main__":
    main()
