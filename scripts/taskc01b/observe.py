"""Observe standard StructuralMechanicsAnalysis without changing assembly or Newton decisions."""
import argparse
import json
from math import hypot
import os
from pathlib import Path
from time import perf_counter

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.ConstitutiveLawsApplication
import KratosMultiphysics.ShellConstitutiveLawsApplication
import KratosMultiphysics.ShellContactApplication
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

import taskc01b_native as native
from scripts.task06b.observe import committed_layers, mises
from scripts.taskc01b.campaign import ROOT, json_file
from scripts.taskc01b.reference import (FaceReference, discrete_plate, prescribed_states, quadrature,
                                         rectangle_overlap)
from tests.test_stock_shell_contact import utility

DOFS = (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z,
        KM.ROTATION_X, KM.ROTATION_Y, KM.ROTATION_Z)
METRICS = json.loads((ROOT / "results/modern_shell_contact/acceptance_metrics.json").read_text())


def maxabs(value):
    return float(np.max(np.abs(value), initial=0.))


def interval(values):
    return [float(np.min(values)), float(np.max(values))] if len(values) else None


def rhs(entity, info):
    vector = KM.Vector()
    entity.CalculateRightHandSide(vector, info)
    return np.array(list(vector))


def wrench(xyz, values):
    return np.r_[values[:, :3].sum(axis=0),
                 (values[:, 3:]+np.cross(xyz, values[:, :3])).sum(axis=0)]


def mortar_samples(slave, master, rs, rm, normal):
    model = KM.Model()
    part = model.CreateModelPart("ContactFaces")
    prop = part.CreateNewProperties(1)
    conditions = []
    for vertices, offset, n in ((slave, rs, -normal), (master, rm, normal)):
        ids = []
        for xyz in vertices+offset:
            i = len(part.Nodes)+1
            part.CreateNewNode(i, *xyz)
            ids.append(i)
        condition = part.CreateNewCondition(f"SurfaceCondition3D{len(ids)}N", len(conditions)+1, ids, prop)
        condition.SetValue(KM.NORMAL, KM.Array3(n.tolist()))
        conditions.append(condition)
    points = KM.Matrix()
    integrator = utility(len(slave), len(master), order=4)
    integrator.TestGetExactIntegration(*conditions, points)
    samples = []
    for i in range(points.Size1()):
        x, y, _ = conditions[0].GetGeometry().GlobalCoordinates(
            KM.Array3([points[i, 0], points[i, 1], 0.]))
        samples.append([x, y, points[i, 2]])
    return np.asarray(samples).reshape(-1, 3), integrator.TestGetExactAreaIntegration(*conditions)


class Observation(StructuralMechanicsAnalysis):
    def __init__(self, data, result):
        parameters = KM.Parameters(Path("ProjectParameters.json").read_text(encoding="utf-8"))
        super().__init__(KM.Model(), parameters)
        self.data = data
        self.result = result
        self.part = None
        solver = self._GetSolver()
        settings = solver.settings
        self.criteria = native.Criteria(settings["residual_relative_tolerance"].GetDouble(),
                                        settings["residual_absolute_tolerance"].GetDouble())
        self.criteria.SetEchoLevel(settings["echo_level"].GetInt())
        self.skyline = native.Skyline()
        solver._CreateConvergenceCriterion = lambda: self.criteria
        solver._CreateLinearSolver = lambda: self.skyline
        self.responses = []
        self.pair_rows = []
        self.pair_steps = []
        self.pressure_rows = []
        self.iterations = []
        self.layer_rows = []
        self.pairs = []
        self.status = "initializing"

    def Initialize(self):
        start = perf_counter()
        super().Initialize()
        self.init_seconds = perf_counter()-start
        self.part = self.model["Structure"]
        self.nodes = list(self.part.Nodes)
        self.index = {node.Id: i for i, node in enumerate(self.nodes)}
        self.positions = np.array([[node.X0, node.Y0, node.Z0] for node in self.nodes])
        self.upper = [self.index[i] for i in self.data["upper_nodes"]]
        self.lower = [self.index[i] for i in self.data["lower_nodes"]]
        self.sides = np.ones(len(self.nodes), dtype=int)
        self.sides[self.upper] = 2
        self.normal = np.array([0., 0., -1. if self.data["swap"] else 1.])
        start = perf_counter()
        for i, (sid, mid) in enumerate(self.data["pairs"], 100):
            slave, master = (self.part.GetElement(el) for el in (sid, mid))
            sids = [self.index[n.Id] for n in slave.GetGeometry()]
            mids = [self.index[n.Id] for n in master.GetGeometry()]
            s, m = self.positions[sids], self.positions[mids]
            hs, hm = (el.Properties[KM.THICKNESS] for el in (slave, master))
            law = self.data["penalty"]
            ref = FaceReference(s, m, self.normal, hs, hm, law)
            samples, cell_area = mortar_samples(s, m, ref.rs, ref.rm, self.normal)
            matched = FaceReference(s, m, self.normal, hs, hm, law, samples)
            actual = self.part.GetCondition(i)
            self.pairs.append((actual, sids+mids, ref, matched))
            self.pair_rows.append(dict(condition=i, slave=sid, master=mid, template=type(actual).__name__,
                dofs=6*(len(s)+len(m)), sample_count=len(samples), area_mm2=actual.ReferenceOverlapArea(),
                raw_weight_sum_mm2=float(samples[:, 2].sum()), raw_cell_area_mm2=cell_area,
                reference_mm2=ref.area, error_mm2=actual.ReferenceOverlapArea()-ref.area,
                reference_face_gap_mm=ref.gap0, reference_mid_gap_mm=ref.midgap,
                slave_thickness_mm=hs, master_thickness_mm=hm))
        self.overlap_probe_seconds = perf_counter()-start
        self.rectangle_area = float(rectangle_overlap(self.data["lower"], self.data["upper"]))
        self.area = sum(r["area_mm2"] for r in self.pair_rows)
        self.ref_area = sum(r["reference_mm2"] for r in self.pair_rows)
        self.status = "initialized"
        self.write()

    def SolveSolutionStep(self):
        info = self.part.ProcessInfo
        step = info[KM.STEP]
        start_calls = self.skyline.calls
        if step == 1 and self.data["group"] == "E02":
            self.extract_elastic_stiffness()
        try:
            ok = super().SolveSolutionStep()
        except RuntimeError as err:
            self.status = "solve_exception"
            self.record_iterations(step, start_calls, False)
            self.write(error=str(err))
            raise
        self.record_iterations(step, start_calls, bool(ok))
        free = sum(not d.IsFixed() for d in self._GetSolver()._GetBuilderAndSolver().GetDofSet())
        if free and not ok:
            self.status = "rejected_before_finalize"
            self.write()
            raise RuntimeError(f"Step {step} failed the native convergence criterion")
        self.collect(step, free, bool(ok), start_calls)
        self.write()
        return ok

    def record_iterations(self, step, start_calls, ok):
        iterations = self.criteria.iterations
        initial = hypot(iterations[0].residual_force, iterations[0].residual_moment) if iterations else None
        for row in iterations:
            residual = hypot(row.residual_force, row.residual_moment)
            self.iterations.append(dict(step=step, iteration=row.number, solve_flag=ok,
                criterion_converged=row.converged, residual_solver_l2=residual,
                residual_translation_l2_N=row.residual_force, residual_rotation_l2_Nmm=row.residual_moment,
                residual_first_postcheck_l2=initial, residual_ratio=residual/initial if initial else None,
                increment_translation_mm=row.du, increment_rotation_rad=row.dr,
                linear_solver_calls=self.skyline.calls-start_calls))

    def extract_elastic_stiffness(self):
        center = self.data["center"]
        self.free_center = (2, 3, 4, 5)
        n = len(self.free_center)
        self.elastic_k = np.zeros((n, n))
        for el in self.part.Elements:
            ids = [node.Id for node in el.GetGeometry()]
            if center not in ids:
                continue
            matrix, vector = KM.Matrix(), KM.Vector()
            el.CalculateLocalSystem(matrix, vector, self.part.ProcessInfo)
            block = [6*ids.index(center)+d for d in self.free_center]
            self.elastic_k += [[matrix[i, j] for j in block] for i in block]

    def compare_discrete_plate(self, state, load, step):
        center = self.index[self.data["center"]]
        vectors = []
        for method in ("native_points", "independent_dense"):
            weights, shapes = [], []
            for _, ids, ref, matched in self.pairs:
                if center not in ids[:len(ref.slave)]:
                    continue
                col = ids.index(center)
                if method == "independent_dense":
                    ref.set_samples(quadrature(ref.polygon, order=24))
                face = matched if method == "native_points" else ref
                weights.extend(face.w)
                shapes.extend(face.ns[:, col])
            interpolation = np.zeros((len(weights), len(self.free_center)))
            interpolation[:, 0] = shapes
            q, force = discrete_plate(self.elastic_k, load[center, list(self.free_center)], interpolation,
                                      np.asarray(weights), self.pairs[0][2].gap0, self.data["penalty"][0])
            vectors.append((q, force))
        q, force = vectors[0]
        return dict(discrete_w_mm=float(q[0]), discrete_contact_N=force,
                    discrete_dof_error=maxabs(state[center, self.free_center]-q),
                    independent_dense_w_mm=float(vectors[1][0][0]),
                    independent_dense_contact_N=vectors[1][1],
                    quadrature_contact_difference_N=force-vectors[1][1],
                    quadrature_w_difference_mm=float(q[0]-vectors[1][0][0]),
                    independent_open_w_mm=float(np.linalg.solve(
                        self.elastic_k, load[center, list(self.free_center)])[0]))

    def collect(self, step, free, ok, start_calls):
        info = self.part.ProcessInfo
        start = perf_counter()
        state = np.array([[n.GetSolutionStepValue(v) for v in DOFS] for n in self.nodes])
        active = np.array([[not n.IsFixed(v) for v in DOFS] for n in self.nodes])
        reaction = np.array([[*n.GetSolutionStepValue(KM.REACTION), *n.GetSolutionStepValue(KM.REACTION_MOMENT)]
                             for n in self.nodes])
        reaction[active] = 0.
        motion = self.data["steps"][step-1]
        expected = prescribed_states(self.data, motion, self.positions, self.sides) if not free else state
        if free and self.data["group"] == "E01":
            expected = expected.copy()
            expected[self.upper, 2] = .05-motion["load"]/200
        input_error = maxabs(state-expected)
        contact, ref_total, structural, external = (np.zeros_like(state) for _ in range(4))
        gaps, midgaps, tangents, predicts, pressures, caps = [], [], [], [], [], []
        relative, analytical_relative, analytical_gap, analytical_pressure = [], [], [], []
        closed = sliding = sticking = pairs_active = 0
        pair_force_error = pair_moment_error = 0.
        for condition, indices, oracle, matched in self.pairs:
            q = state[indices]
            observed = rhs(condition, info).reshape(-1, 6)
            contact[indices] += observed
            sampled = matched.response(q, commit=ok or not free)
            independent = (oracle.response(expected[indices], commit=ok or not free)
                           if self.data["group"] != "E02" else sampled)
            reference = sampled if self.data["group"] in ("E02", "E03") else independent
            ref_total[indices] += reference["rhs"]
            err = observed-reference["rhs"]
            pair_force_error = max(pair_force_error, maxabs(err[:, :3]))
            pair_moment_error = max(pair_moment_error, maxabs(err[:, 3:]))
            count = int(sampled["active"].sum())
            pairs_active += bool(count)
            closed += count
            sliding += int(sampled["sliding"].sum())
            sticking += int(sampled["sticking"].sum())
            if self.data["group"] == "N02":
                split = len(oracle.slave)
                self.pair_steps.append(dict(step=step, condition=condition.Id,
                    actual_slave_contact=observed[:split].sum(axis=0).tolist(),
                    reference_slave_contact=reference["rhs"][:split].sum(axis=0).tolist(),
                    actual_master_contact=observed[split:].sum(axis=0).tolist(),
                    reference_master_contact=reference["rhs"][split:].sum(axis=0).tolist(),
                    actual_nodal_rhs=observed.tolist(), reference_nodal_rhs=reference["rhs"].tolist(),
                    actual_wrench_N_Nmm=wrench(self.positions[indices], observed).tolist(),
                    reference_wrench_N_Nmm=wrench(self.positions[indices], reference["rhs"]).tolist()))
            gaps.extend(sampled["gap"])
            midgaps.extend(sampled["gap"]+matched.midgap-matched.gap0)
            relative.extend(sampled["relative"])
            analytical_relative.extend(independent["relative"])
            analytical_gap.extend(independent["gap"])
            analytical_pressure.extend(independent["pressure"])
            pressures.extend(sampled["pressure"])
            tangents.extend(sampled["tangential"])
            predicts.extend(sampled["predictor"])
            caps.extend(sampled["cap"])
            if free and self.data["group"] in ("E02", "E03"):
                for (x, y), w, gap, p, tau in zip(matched.xy, matched.w, sampled["gap"],
                                                 sampled["pressure"], sampled["tangential"]):
                    self.pressure_rows.append(dict(step=step, condition=condition.Id, x_mm=x, y_mm=y,
                        area_weight_mm2=w, gap_mm=gap, pressure_MPa=p, tangent_x_MPa=tau[0],
                        tangent_y_MPa=tau[1], active=bool(gap < 0.)))
        for el in self.part.Elements:
            ids = [self.index[n.Id] for n in el.GetGeometry()]
            structural[ids] += rhs(el, info).reshape(-1, 6)
        for cond in self.part.Conditions:
            if cond.Id < 100:
                ids = [self.index[n.Id] for n in cond.GetGeometry()]
                external[ids, :3] += rhs(cond, info).reshape(-1, 3)
        total_rhs = contact+structural+external
        reaction_error = maxabs((reaction+total_rhs)[~active])
        residual = maxabs(total_rhs[active])
        total = external+reaction
        contact_wrench = wrench(self.positions, contact)
        global_wrench = wrench(self.positions, total)
        reference_wrench = wrench(self.positions, ref_total)
        upper_contact = contact[self.upper].sum(axis=0)
        lower_contact = contact[self.lower].sum(axis=0)
        contact_slave = lower_contact if self.data["swap"] else upper_contact
        gap0 = self.pairs[0][2].gap0
        predicted_wrench = np.cross(gap0*self.normal, contact_slave[:3])
        rel = np.array(relative).reshape(-1, 3)
        analytical_rel = np.array(analytical_relative).reshape(-1, 3)
        final_iteration = self.criteria.iterations[-1] if free and self.criteria.iterations else None
        row = dict(step=step, status="accepted_equilibrium" if free else "prescribed_reaction",
            free_dofs=free, native_solve_flag=ok, nonlinear_iterations=info[KM.NL_ITERATION_NUMBER],
            linear_solver_calls=self.skyline.calls-start_calls,
            residual_solver_l2=hypot(final_iteration.residual_force, final_iteration.residual_moment)
            if final_iteration else None,
            active_points=closed, active_pairs=pairs_active, stick_points=sticking, slip_points=sliding,
            condition_count=len(self.pairs), sample_count=sum(p["sample_count"] for p in self.pair_rows),
            area_mm2=self.area, reference_area_mm2=self.rectangle_area, summed_pair_reference_mm2=self.ref_area,
            partition_area_error_mm2=self.ref_area-self.rectangle_area, area_error_mm2=self.area-self.rectangle_area,
            max_pair_area_error_mm2=max(abs(p["error_mm2"]) for p in self.pair_rows),
            reference_gap_mm=gap0, reference_mid_gap_mm=self.pairs[0][2].midgap,
            gap_range_mm=interval(gaps), midsurface_gap_range_mm=interval(midgaps),
            analytical_gap_range_mm=interval(analytical_gap),
            analytical_pressure_range_MPa=interval(analytical_pressure),
            pressure_range_MPa=interval(pressures), cap_range_MPa=interval(caps),
            relative_x_range_mm=interval(rel[:, 0]), relative_y_range_mm=interval(rel[:, 1]),
            relative_z_range_mm=interval(rel[:, 2]), predictor_x_range_MPa=interval(np.array(predicts).reshape(-1, 3)[:, 0]),
            tangent_x_range_MPa=interval(np.array(tangents).reshape(-1, 3)[:, 0]),
            reference_relative_max_mm=maxabs(analytical_rel), input_or_displacement_error_mm_rad=input_error,
            load_N=external[:, :3].sum(axis=0).tolist(),
            contact_lower=lower_contact.tolist(), contact_upper=upper_contact.tolist(),
            reference_lower=ref_total[self.lower].sum(axis=0).tolist(),
            reference_upper=ref_total[self.upper].sum(axis=0).tolist(),
            reaction_lower=reaction[self.lower].sum(axis=0).tolist(),
            reaction_upper=reaction[self.upper].sum(axis=0).tolist(),
            max_pair_nodal_force_error_N=pair_force_error, max_pair_nodal_moment_error_Nmm=pair_moment_error,
            nodal_forces_N=contact[:, :3].tolist(), reference_nodal_forces_N=ref_total[:, :3].tolist(),
            nodal_moments_Nmm=contact[:, 3:].tolist(), reference_nodal_moments_Nmm=ref_total[:, 3:].tolist(),
            resultant_force_error_N=max(maxabs((contact-ref_total)[self.upper, :3].sum(axis=0)),
                                       maxabs((contact-ref_total)[self.lower, :3].sum(axis=0))),
            resultant_moment_error_Nmm=max(maxabs((contact-ref_total)[self.upper, 3:].sum(axis=0)),
                                          maxabs((contact-ref_total)[self.lower, 3:].sum(axis=0))),
            contact_wrench=contact_wrench.tolist(), reference_contact_wrench=reference_wrench.tolist(),
            expected_reference_contact_net_moment_Nmm=predicted_wrench.tolist(),
            global_wrench=global_wrench.tolist(), global_current_position_wrench=wrench(
                self.positions+state[:, :3], total).tolist(),
            force_balance_N=maxabs(global_wrench[:3]),
            corrected_moment_balance_Nmm=maxabs(global_wrench[3:]+predicted_wrench),
            contact_wrench_model_error_Nmm=maxabs(contact_wrench[3:]-predicted_wrench),
            total_assembly_reaction_error_N_Nmm=reaction_error, free_direct_residual_max_N_Nmm=residual,
            evaluation_seconds=perf_counter()-start)
        if pressures and max(pressures)-min(pressures) <= METRICS["prescribed_traction_MPa"]:
            row["uniform_pressure_from_native_force_MPa"] = float(contact_slave[:3] @ self.normal/self.rectangle_area)
            row["uniform_pressure_error_MPa"] = abs(row["uniform_pressure_from_native_force_MPa"] -
                                                    float(np.mean(analytical_pressure)))
        if self.data["group"] == "E01":
            row.update(slave_w_mm=state[self.upper, 2].tolist(), target_w_mm=.05-motion["load"]/200)
        if self.data["center"] is not None:
            center = self.index[self.data["center"]]
            row.update(center_w_mm=float(state[center, 2]), center_rotation_rad=state[center, 3:].tolist(),
                       center_nodal_contact_force_N=contact[center, :3].tolist())
        if self.data["group"] == "E02":
            row.update(self.compare_discrete_plate(state, external, step))
            row["matched_contact_force_error_N"] = abs(upper_contact[2]-row["discrete_contact_N"])
        row["force_error_normalized"] = row["resultant_force_error_N"]/max(1., maxabs(row["reference_upper"][:3]))
        row["moment_error_normalized"] = row["resultant_moment_error_Nmm"]/max(1., maxabs(row["reference_upper"][3:]))
        row["physical_pass"] = self.passes(row)
        self.responses.append(row)

    def passes(self, row):
        valid = (row["max_pair_area_error_mm2"] <= METRICS["prescribed_area_mm2"] and
            abs(row["partition_area_error_mm2"]) <= METRICS["prescribed_area_mm2"] and
            abs(row["area_error_mm2"]) <= METRICS["prescribed_area_mm2"] and
            max(row["resultant_force_error_N"], row["max_pair_nodal_force_error_N"],
                row["force_balance_N"]) <= METRICS["prescribed_force_N"] and
            max(row["resultant_moment_error_Nmm"], row["max_pair_nodal_moment_error_Nmm"],
                row["contact_wrench_model_error_Nmm"]) <= METRICS["prescribed_moment_Nmm"] and
            row["corrected_moment_balance_Nmm"] <= METRICS["structural_moment_Nmm"] and
            row["total_assembly_reaction_error_N_Nmm"] <= METRICS["structural_force_N"])
        if row["free_dofs"]:
            valid &= (row["native_solve_flag"] and row["residual_solver_l2"] <=
                      METRICS["structural_free_residual_solver_l2"])
        else:
            valid &= row["input_or_displacement_error_mm_rad"] <= METRICS["prescribed_gap_mm"]
        if "uniform_pressure_error_MPa" in row:
            valid &= row["uniform_pressure_error_MPa"] <= METRICS["prescribed_traction_MPa"]
        if self.data["group"] == "E01":
            valid &= row["input_or_displacement_error_mm_rad"] <= METRICS["free_patch_displacement_mm"]
        if self.data["group"] == "E02":
            valid &= (row["discrete_dof_error"] <= METRICS["flexible_same_discrete_displacement_mm"] and
                      row["matched_contact_force_error_N"] <= METRICS["flexible_same_discrete_contact_N"])
        return bool(valid)

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        step = self.part.ProcessInfo[KM.STEP]
        if self.data["group"] == "E03":
            law = "P" if self.data["law"] == "PlaneStressJ2ProjectedLaw" else "C"
            data = []
            for el in self.part.GetSubModelPart("Slave").Elements:
                snapshot = native.element_snapshot(el).decode()
                for gp, (strain, stress, alpha, _) in enumerate(committed_layers(snapshot, law, 5, 4), 1):
                    for z, (e, s, a, vm) in enumerate(zip(strain, stress, alpha, mises(stress)), 1):
                        data.append(dict(step=step, element=el.Id, surface_point=gp, layer=z,
                                         strain=e.tolist(), stress_MPa=s.tolist(), alpha=a, mises_MPa=vm))
            if len(data) != 80:
                raise RuntimeError(f"Expected 80 committed slave shell layers, captured {len(data)}")
            self.layer_rows.extend(data)
            self.responses[-1].update(plastic_points=sum(r["alpha"] > 1e-10 for r in data),
                                      max_alpha=max(r["alpha"] for r in data),
                                      max_mises_MPa=max(r["mises_MPa"] for r in data))
        self.status = "completed_step"
        self.write()

    def write(self, **extra):
        json_file(self.result, dict(status=self.status, case=self.data["name"],
                                    environment=os.environ["CONTACT_ENV"], pair_geometry=self.pair_rows,
                                    pair_steps=self.pair_steps,
                                    responses=self.responses, newton=self.iterations, layers=self.layer_rows,
                                    pressure=self.pressure_rows, init_seconds=getattr(self, "init_seconds", None),
                                    overlap_probe_seconds=getattr(self, "overlap_probe_seconds", None), **extra))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("definitions", type=Path)
    parser.add_argument("name")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    cases = json.loads(args.definitions.read_text(encoding="utf-8"))
    analysis = Observation(next(c for c in cases if c["name"] == args.name), args.output)
    try:
        analysis.Run()
    except Exception as exc:
        analysis.write(error=str(exc))
        raise
    analysis.status = "completed"
    analysis.write()
    if not all(row["physical_pass"] for row in analysis.responses):
        raise SystemExit("Physical acceptance checks failed; see recorded response.")


if __name__ == "__main__":
    main()
