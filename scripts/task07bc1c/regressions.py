"""Verify activation, checked solves and accepted-step ownership for C."""

import argparse
from pathlib import Path

import numpy as np

from scripts.task07bb import native as N
from scripts.task07bc1.campaign import Evidence
from scripts.task07bc1.fixtures import nodes, targets
from scripts.task07bc1.native_element import KM, STABILIZATION, NativeElement, trace
from scripts.task07bc1.operators import Operators
from scripts.task07bc1b.acceptance import variables
from scripts.task07bc1b.campaign import fingerprint, rank_controls
from scripts.task07bc1b.lifecycle import aggregation, failure, order, serialize
from scripts.task07bc1b.native import LocalElement
from scripts.task07bc1b.solver import GuardedFixture
from scripts.task07bc1c.oracle import response
from scripts.taskc02.fail_fast import UnacceptedStep


def scope(ev, out):
    xy = nodes("square")
    for label, factor in (("implicit", None), ("negative", -.01), ("NaN", float("nan")),
                          ("infinite", float("inf")), ("out_of_range", np.nextafter(.2, 1.))):
        native = LocalElement(xy, factor, initialize=False)
        reason = failure(lambda: trace.initialize(native.element, native.info), "STABILIZATION_FACTOR")
        ev.add("activation_scope_checks", case=label, status="REJECTED_AS_EXPECTED", reason=reason)
    for factor in (0., .1, .2):
        native = LocalElement(xy, factor)
        native.begin()
        native.system()
        assert native.authorize()[3] <= 1.
        ev.add("activation_scope_checks", case="valid_explicit", factor=factor, status="PASS")
    for label, points in (
        ("nonconvex", np.array([[0, 0, 0], [20, 0, 0], [1, 1, 0], [0, 20, 0]])),
        ("warped", xy + [[0, 0, 1], [0, 0, 0], [0, 0, 0], [0, 0, 0]]),
    ):
        native = LocalElement(points, .1, initialize=False)
        reason = failure(lambda: trace.initialize(native.element, native.info), "convex planar")
        ev.add("activation_scope_checks", case=label, status="REJECTED_AS_EXPECTED", reason=reason)
    native = NativeElement(xy, .1, initialize=False)
    native.props.SetValue(variables()[0], N.FY*N.THICKNESS)
    coro = native.part.CreateNewElement("MITCThickShellCorotationalElement3D4N", 2, [1, 2, 3, 4], native.props)
    reason = failure(lambda: trace.initialize(coro, native.info), "only with linear kinematics")
    ev.add("activation_scope_checks", case="corotational_experimental", status="REJECTED_AS_EXPECTED", reason=reason)

    _, u = targets(Operators(xy), "P05")
    for name in ("factor", "thickness", "modulus", "poisson", "reference_geometry"):
        native = LocalElement(xy, .1)
        native.begin()
        native.set_target(u)
        native.authorize()
        native.finalize()
        history = fingerprint(native)
        native.begin()
        native.authorize()
        if name == "factor":
            native.props.SetValue(STABILIZATION, .05)
        elif name == "reference_geometry":
            native.nodes[0].X0 += .01
        elif name == "thickness":
            native.props.SetValue(KM.THICKNESS, N.THICKNESS * 1.05)
        else:
            variable, value = ((KM.YOUNG_MODULUS, 1.05*N.E) if name == "modulus" else
                               (KM.POISSON_RATIO, 0.25))
            native.props.GetSubProperties(2).SetValue(variable, value)
        reason = failure(native.authorize, "reference geometry or section configuration changed")
        assert fingerprint(native) == history and native.trial() is None
        failure(native.finalize, "actual target")
        ev.add("activation_scope_checks", case=f"committed_change_{name}",
               status="REJECTED_AS_EXPECTED", committed_unchanged=True, reason=reason)

    native = LocalElement(xy, .1)
    native.begin()
    native.set_target(u)
    native.authorize()
    native.finalize()
    prototype = N.NativeSection(density=7.85e-9)
    native.props.SetValue(KM.CONSTITUTIVE_LAW, prototype.law)
    path = out / "positive_drilling_element_restart"
    serialize(native.part, path)
    restored = KM.Model()
    reason = failure(lambda: KM.Serializer(str(path)).Load("ModelPart", restored.CreateModelPart("MITC4")),
                     "does not support structural restart")
    ev.add("activation_scope_checks", case="initialized_restart", status="REJECTED_AS_EXPECTED", reason=reason)


def step_controls(ev):
    configs = (("prescribed_only_positive", "square", "P05", (), .1, .004, 20, 1),
               ("fail_fast_positive", "distorted", "P05", (6, 14, 16, 19, 21), .1, .004, 1, 1))
    for case in configs:
        stage = GuardedFixture(ev, case, observe=False)
        # Match the designed manufactured loads to the candidate potential.
        stage.drill = lambda u, _blocks: response(stage.ops, u, stage.factor)[1:]
        try:
            stage.RunSolutionLoop()
        except UnacceptedStep as failure_reason:
            assert stage.name == "fail_fast_positive" and stage.finalized == stage.outputs == 0
            assert fingerprint(stage.native) == stage.before_history
            status, reason = "REJECTED_AS_EXPECTED", str(failure_reason)
        else:
            assert stage.name == "prescribed_only_positive" and stage.finalized == stage.outputs == 1
            assert np.max(stage.native.section_output(N.LAYER_ALPHA)) > 0.
            status, reason = "ACCEPTED", ""
        ev.add("rejection_and_acceptance_checks", case=stage.name, factor=stage.factor,
               status=status, finalizations=stage.finalized, outputs=stage.outputs, reason=reason)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    ev = Evidence()
    try:
        scope(ev, args.out)
        step_controls(ev)
        for factor in (0., .1):
            for name, run in (("assembly_order_and_target_identity", lambda trial: order(
                    trial, factor, "reference geometry or section configuration changed")),
                    ("multi_element_guard", lambda trial: aggregation(trial, factor)),
                    ("R03_rank", lambda trial: rank_controls(trial, factor))):
                trial = Evidence()
                run(trial)
                for table, rows in trial.tables.items():
                    for row in rows:
                        ev.add(f"regression_{table}", factor=factor, **row)
                ev.add("rejection_and_acceptance_checks", case=name, factor=factor, status="PASS")
        print("Activation, both assembly orders, initialized restart, rank and guarded finalization checked")
    finally:
        ev.flush(args.out)


if __name__ == "__main__":
    main()
