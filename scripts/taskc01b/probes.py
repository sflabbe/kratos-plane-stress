"""Bounded native interface, tangent, input and history checks for C01b."""
import argparse
from collections import defaultdict
import json
from pathlib import Path

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.ShellContactApplication as SCA
from KratosMultiphysics.ShellContactApplication.assign_fixed_shell_contact_pairs_process import (
    AssignFixedShellContactPairsProcess,
)

from scripts.taskc01b.campaign import json_file
from scripts.taskc01b.generate import ELEMENT
from scripts.taskc01b.observe import DOFS, METRICS, maxabs, native, rhs
from scripts.taskc01b.reference import FaceReference

NAMES = {(3, 3): "3D3N", (3, 4): "3D3N4N", (4, 3): "3D4N3N", (4, 4): "3D4N"}


def fixture(ns, nm, *, gap=.05, mu=.3, kt=1., invalid=None):
    model = KM.Model()
    part = model.CreateModelPart("Probe", 2)
    for var in (KM.DISPLACEMENT, KM.ROTATION, KM.REACTION, KM.REACTION_MOMENT):
        part.AddNodalSolutionStepVariable(var)
    info = part.ProcessInfo
    info[KM.IS_RESTARTED] = False
    for pid, thickness in ((1, 2.), (2, 4.)):
        part.CreateNewProperties(pid)[KM.THICKNESS] = thickness
    props = part.CreateNewProperties(3)
    props[KM.INITIAL_PENALTY] = -2. if invalid == "negative_penalty" else 2.
    props[SCA.SHELL_CONTACT_TANGENTIAL_PENALTY] = kt
    props[KM.FRICTION_COEFFICIENT] = mu
    elements = []
    for side, (size, z) in enumerate(((nm, 0.), (ns, 3.+gap)), 1):
        plane = [(0., 0.), (10., 0.), (10., 10.), (0., 10.)][:size]
        ids = []
        for i, (x, y) in enumerate(plane):
            nid = 10*side+i
            dz = .2 if invalid == "nonplanar" and side == 2 and i == 1 else 0.
            dx = .2 if invalid == "nonaffine" and side == 2 and i == 2 else 0.
            node = part.CreateNewNode(nid, x+dx, y, z+dz)
            for d, (var, reaction) in enumerate(zip(DOFS, (KM.REACTION_X, KM.REACTION_Y, KM.REACTION_Z,
                                                            KM.REACTION_MOMENT_X, KM.REACTION_MOMENT_Y,
                                                            KM.REACTION_MOMENT_Z))):
                if invalid == "missing_dof" and side == 2 and i == 0 and d == 5:
                    continue
                node.AddDof(var, reaction)
                node.GetDof(var).EquationId = 6*nid+d
            ids.append(nid)
        if side == 2 and invalid != "orientation":
            ids = [ids[0], *ids[:0:-1]]
        if side == 2 and invalid == "shared_nodes":
            ids[-1] = next(iter(part.GetElement(1).GetGeometry())).Id
        elements.append(part.CreateNewElement(ELEMENT["tri" if size == 3 else "quad"],
                                              side, ids, part.GetProperties()[side]))
    return model, part, elements


def attach(part, cid=100):
    c = SCA.AddFixedPairShellContactCondition(part, cid, 2, 1, 3)
    c.Initialize(part.ProcessInfo)
    return c


def assign(nodes, q, solution_step=0):
    for node, values in zip(nodes, q):
        for var, value in zip(DOFS, values):
            node.SetSolutionStepValue(var, solution_step, float(value))


def coords(nodes):
    return np.array([[n.X0, n.Y0, n.Z0] for n in nodes])


def status(ok):
    return "PASS" if ok else "FAIL"


def local_and_tangent(evidence):
    for (ns, nm), suffix in NAMES.items():
        name = "FixedPairShellContactCondition" + suffix
        for state in ("open", "frictionless", "stick", "slide"):
            mu = 0. if state == "frictionless" else .3
            model, part, (master, slave) = fixture(ns, nm, mu=mu)
            condition = attach(part)
            info = part.ProcessInfo
            nodes = list(slave.GetGeometry()) + list(master.GetGeometry())
            n = len(nodes)
            q = np.zeros((n, 6))
            q[:ns, :3] = [.15, .09, -.15] if state == "slide" else [.012, -.01, -.15]
            q[:ns, 2] = .02 if state == "open" else -.15
            q[:ns, 3:] = [.0004, -.001, .0003]
            assign(nodes, q)
            assign(nodes, 1e-4*np.arange(n*6).reshape(n, 6), solution_step=1)
            lhs, res = map(np.asarray, native.local(condition, info, True))
            parts_lhs, parts_rhs = map(np.asarray, native.local(condition, info, False))
            if state == "open":
                expect_eqs = [node.GetDof(var).EquationId for node in nodes for var in DOFS]
                dofs = condition.GetDofList(info)
                try:
                    part.CreateNewCondition(name, 999, [n.Id for n in nodes[:ns]], part.GetProperties()[3])
                except RuntimeError as err:
                    registration_message = str(err)
                else:
                    registration_message = "Unexpected single-geometry construction"
                row = dict(template=name, local_size=n*6, lhs_shape=list(lhs.shape), rhs_size=len(res),
                           registration="requires two geometries via the pairing process" in registration_message,
                           registration_message=registration_message, constructed=type(condition).__name__,
                           underlying_slave_nodes=[node.Id for node in slave.GetGeometry()],
                           underlying_master_nodes=[node.Id for node in master.GetGeometry()],
                           equation_ids=list(condition.EquationIdVector(info)),
                           expected_equation_ids=expect_eqs,
                           dof_variables=[d.GetVariable().Name() for d in dofs],
                           dof_equation_ids=[d.EquationId for d in dofs],
                           max_values_step0_error=maxabs(np.asarray(native.values(condition, 0))-q.ravel()),
                           max_values_step1_error=maxabs(np.asarray(native.values(condition, 1))-1e-4*np.arange(n*6)),
                           separate_lhs_abs=maxabs(lhs-parts_lhs), separate_rhs_abs=maxabs(res-parts_rhs),
                           shared_contact_properties=condition.Properties.Id == 3,
                           size_match=lhs.shape == (n*6, n*6) and len(res) == n*6)
                row["status"] = status(row["registration"] and row["constructed"] == name
                    and row["equation_ids"] == row["dof_equation_ids"] == expect_eqs and row["size_match"]
                    and row["dof_variables"] == [v.Name() for v in DOFS]*n
                    and row["max_values_step0_error"] == row["max_values_step1_error"] == 0.
                    and row["shared_contact_properties"])
                evidence["native_local_system_checks"].append(row)
            scale = np.tile([1.]*3 + [1./METRICS["tangent_characteristic_length_mm"]]*3, n)
            oracle = FaceReference(coords(nodes[:ns]), coords(nodes[ns:]), [0., 0., 1.], 4., 2., (2., 1., mu))
            fd = np.zeros_like(lhs)
            crossings = []
            base = oracle.response(q)
            for col in range(n*6):
                h = METRICS["tangent_translation_step_mm" if col % 6 < 3 else "tangent_rotation_step_rad"]
                plus, minus = q.copy(), q.copy()
                plus.flat[col] += h
                minus.flat[col] -= h
                assign(nodes, plus)
                positive = rhs(condition, info)
                assign(nodes, minus)
                negative = rhs(condition, info)
                fd[:, col] = -(positive-negative)/(2*h)
                for perturbed in (plus, minus):
                    trial = oracle.response(perturbed)
                    if any(not np.array_equal(base[flag], trial[flag])
                           for flag in ("active", "sliding", "sticking")):
                        crossings.append(col)
                        break
            assign(nodes, q)
            scaled = np.outer(scale, scale)
            error = (lhs-fd)*scaled
            normalized = maxabs(error)/max(1., maxabs(fd*scaled))
            reshaped = lhs.reshape(n, 6, n, 6)
            fd_reshaped = fd.reshape(reshaped.shape)
            # A uniform slave normal perturbation changes the cap everywhere.
            dt = reshaped[:ns, :2, :ns, 2].sum(axis=(0, 2))
            dt_fd = fd_reshaped[:ns, :2, :ns, 2].sum(axis=(0, 2))
            tau = base["predictor"][0, :2]
            cap_derivative = -mu*2.*oracle.area*tau/np.linalg.norm(tau) if state == "slide" else np.zeros(2)
            evidence["contact_tangent_checks"].append(dict(template=name, state=state,
                columns=n*6, crossing_columns=crossings, scaled_abs_N_per_mm=maxabs(error),
                scaled_relative=normalized, translation_translation_abs_N_per_mm=maxabs((lhs-fd).reshape(
                    n, 6, n, 6)[:, :3, :, :3]), translation_rotation_abs_N=maxabs((lhs-fd).reshape(
                    n, 6, n, 6)[:, :3, :, 3:]), rotation_rotation_abs_Nmm=maxabs((lhs-fd).reshape(
                    n, 6, n, 6)[:, 3:, :, 3:]), scaled_nonsymmetry_N_per_mm=maxabs((lhs-lhs.T)*scaled),
                separate_lhs_abs=maxabs(lhs-parts_lhs), separate_rhs_abs=maxabs(res-parts_rhs),
                cap_coupling_N_per_mm=dt.tolist(), cap_coupling_fd_N_per_mm=dt_fd.tolist(),
                cap_coupling_reference_N_per_mm=cap_derivative.tolist(),
                cap_coupling_error_N_per_mm=maxabs(dt-cap_derivative),
                status=status(not crossings and normalized <= METRICS["tangent_scaled_relative"]
                    and maxabs(lhs-parts_lhs) == maxabs(res-parts_rhs) == 0.
                    and maxabs(dt-cap_derivative) <= 1e-6)))


def history(evidence):
    model, part, (master, slave) = fixture(4, 4)
    first, second = [attach(part, cid) for cid in (100, 101)]
    nodes = list(slave.GetGeometry()) + list(master.GetGeometry())
    info = part.ProcessInfo
    cases = [
        ("initial_stick", .02, -.15, 100, False),
        ("repeated_identical_trial", .02, -.15, 100, False),
        ("rejected_sliding_trial_A", .17, -.15, 100, False),
        ("trial_B_after_A", .02, -.15, 100, False),
        ("rejected_opening", .15, .02, 100, False),
        ("trial_after_opening", .02, -.15, 100, False),
        ("commit_sliding", .17, -.15, 100, True),
        ("trial_after_sliding_commit", .145, -.15, 100, False),
        ("independent_condition_shared_properties", .145, -.15, 101, False),
        ("commit_open", .25, .02, 100, True),
        ("recontact_at_reset_position", .25, -.15, 100, True),
        ("renewed_loading_after_recontact", .27, -.15, 100, False),
    ]
    refs = {c.Id: FaceReference(coords(nodes[:4]), coords(nodes[4:]), [0., 0., 1.], 4., 2., (2., 1., .3))
            for c in (first, second)}
    for name, x, z, cid, commit in cases:
        c = part.GetCondition(cid)
        q = np.zeros((8, 6))
        q[:4, (0, 2)] = [x, z]
        assign(nodes, q)
        actual = rhs(c, info).reshape(-1, 6)
        ref = refs[cid].response(q, commit=commit)["rhs"]
        if commit:
            native.finalize_condition(c, info)
        error = maxabs(actual-ref)
        evidence["contact_history_checks"].append(dict(case=name, condition=cid, x_mm=x, z_mm=z,
            finalized=commit, contact_properties_id=c.Properties.Id, slave_force_N=actual[:4, :3].sum(axis=0).tolist(),
            reference_slave_force_N=ref[:4, :3].sum(axis=0).tolist(), max_nodal_error=error,
            status=status(error <= METRICS["prescribed_force_N"])))


def negatives(evidence):
    def reject(name, expected, operation):
        observed = ""
        try:
            operation()
        except (RuntimeError, ValueError) as err:
            observed = str(err)
        evidence["input_validation_checks"].append(dict(case=name, expected_message=expected,
            observed_message=observed, status=status(expected in observed)))

    def malformed(name, **options):
        model, part, _ = fixture(4, 4, invalid=name, **options)
        attach(part)

    for name, message in (("orientation", "Reference face normals must be opposed"),
                          ("missing_dof", "Missing shell DOF ROTATION_Z"),
                          ("negative_penalty", "Invalid penalty or friction coefficient"),
                          ("nonplanar", "Nonplanar face"),
                          ("nonaffine", "V1 requires parallelogram QUAD4 faces"),
                          ("shared_nodes", "Contact pair must have distinct physical nodes")):
        reject(name, message, lambda: malformed(name))
    reject("friction_with_zero_tangential_penalty", "Invalid penalty or friction coefficient",
           lambda: malformed(None, kt=0.))
    model, part, _ = fixture(4, 4)
    info = part.ProcessInfo

    def process(pairs):
        parameters = KM.Parameters(json.dumps(dict(model_part_name="Probe", first_condition_id=100,
                                                  properties_id=3, pairs=pairs)))
        AssignFixedShellContactPairsProcess(model, parameters).ExecuteInitialize()

    reject("self_pair", "Duplicate or self contact pair", lambda: process([[1, 1]]))
    reject("duplicate_reversed_pair", "Duplicate or self contact pair", lambda: process([[2, 1], [1, 2]]))
    reject("duplicate_native_condition_id", "Duplicate condition ID or self-pair", lambda: attach(part))
    c = part.GetCondition(100)
    reject("single_geometry_construction", "requires two geometries via the pairing process",
           lambda: part.CreateNewCondition("FixedPairShellContactCondition3D4N", 102, [20, 23, 22, 21],
                                           part.GetProperties()[3]))
    reject("clone", "Fixed-pair contact cannot be cloned", lambda: native.clone(c))
    reject("condition_serialization", "Fixed-pair contact restart is not supported", lambda: native.condition_snapshot(c))
    info[KM.IS_RESTARTED] = True
    reject("pair_process_restart", "Fixed-pair contact V1 does not support restart", lambda: process([[2, 1]]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    evidence = defaultdict(list)
    try:
        local_and_tangent(evidence)
        history(evidence)
        negatives(evidence)
    finally:
        json_file(args.output, evidence)
    for table, rows in evidence.items():
        print(f"{table} {len(rows)} rows; {sum(row['status'] != 'PASS' for row in rows)} failed")
    if any(row["status"] != "PASS" for rows in evidence.values() for row in rows):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
