"""Compare the loaded native five-component law with the independent 3D oracle."""

import argparse
from collections import Counter
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys

import KratosMultiphysics as KM
import KratosMultiphysics.ShellConstitutiveLawsApplication as SCL
import KratosShellConstitutiveLawsApplication as binding
import numpy as np

from scripts.task07a.build import REVISION, STOCK_CORE
from tests.common import MaterialPoint
from verification.five_component_reference import (
    Constrained3D, History, PDEV, engineering_to_mandel, expand_engineering,
    mandel_to_engineering, mandel_to_tensor, rotation_operators, tensor_to_mandel,
    tensor_to_retained, retained_to_tensor,
)

S235 = (210000., .3, 235.)
SEED = 20260903
NAME = "PlaneStressJ2Projected5DLaw"
COMPONENTS = ("xx", "yy", "xy", "yz", "xz")
ALPHA = SCL.SHELL_CL_EQUIVALENT_PLASTIC_STRAIN
DISSIPATION = SCL.SHELL_CL_PLASTIC_DISSIPATION
CORRECTIONS = SCL.SHELL_CL_LOCAL_RETURN_ITERATIONS
TENSOR = KM.KratosGlobals.GetVariable("PLASTIC_STRAIN_TENSOR")
VON_MISES = KM.KratosGlobals.GetVariable("VON_MISES_STRESS")


def json_file(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def matrix(value, size):
    return np.array([[value[i, j] for j in range(size)] for i in range(size)])


def cells(values):
    return json.dumps(np.asarray(values).tolist(), separators=(",", ":"), allow_nan=False)


def components(prefix, values):
    return {f"{prefix}_{name}": float(value) for name, value in zip(COMPONENTS, values, strict=True)}


class Table:
    def __init__(self, path, first):
        self.stream = path.open("w", newline="", encoding="utf-8")
        self.writer = csv.DictWriter(self.stream, first, lineterminator="\n")
        self.writer.writeheader()
        self.count = 0
        self.failures = 0

    def append(self, row):
        self.writer.writerow(row)
        self.count += 1
        self.failures += row.get("status") == "FAIL"


class Evidence:
    def __init__(self, out, acceptance):
        self.out = out
        self.out.mkdir(parents=True, exist_ok=True)
        self.limits = json.loads(acceptance.read_text(encoding="utf-8"))
        json_file(self.out / "acceptance_metrics.json", self.limits)
        self.tables = {}
        self.worst = {}

    def add(self, table, **row):
        if table not in self.tables:
            self.tables[table] = Table(self.out / f"{table}.csv", row)
        self.tables[table].append(row)

    def check(self, table, case, error, tolerance):
        self.add(table, case=case, absolute_error=error, tolerance=tolerance,
                 status="PASS" if error <= tolerance else "FAIL")

    def track(self, metric, case, value, target, material):
        if metric not in self.worst or value > self.worst[metric]["value"]:
            self.worst[metric] = dict(case=case, value=float(value),
                                      target=list(map(float, target)), material=list(material))

    def close(self):
        for table in self.tables.values():
            table.stream.close()


class NativePoint:
    def __init__(self, material=S235):
        self.model = KM.Model()
        self.part = self.model.CreateModelPart("Point")
        self.process = self.part.ProcessInfo
        self.props = self.part.CreateNewProperties(1)
        for variable, value in zip((KM.YOUNG_MODULUS, KM.POISSON_RATIO, KM.YIELD_STRESS), material, strict=True):
            self.props.SetValue(variable, value)
        for i, xyz in enumerate(((0., 0., 0.), (1., 0., 0.), (0., 1., 0.)), 1):
            self.part.CreateNewNode(i, *xyz)
        self.element = self.part.CreateNewElement("ShellThinElement3D3N", 1, [1, 2, 3], self.props)
        self.geometry = self.element.GetGeometry()
        self.shape = KM.Vector(3, 1. / 3.)
        self.law = KM.ConstitutiveLaw().Create(KM.Parameters(json.dumps({"name": NAME})))
        self.law.Check(self.props, self.geometry, self.process)
        self.reset()
        self.parameters = KM.ConstitutiveLawParameters(self.geometry, self.props, self.process)
        self.strain, self.stress, self.tangent = KM.Vector(5, 0.), KM.Vector(5, 0.), KM.Matrix(5, 5, 0.)
        self.parameters.SetStrainVector(self.strain)
        self.parameters.SetStressVector(self.stress)
        self.parameters.SetConstitutiveMatrix(self.tangent)
        self.parameters.SetShapeFunctionsValues(self.shape)
        self.options = self.parameters.GetOptions()
        self.options.Set(KM.ConstitutiveLaw.USE_ELEMENT_PROVIDED_STRAIN, True)

    def reset(self):
        self.law.InitializeMaterial(self.props, self.geometry, self.shape)

    def set_target(self, target):
        for i, value in enumerate(target):
            self.strain[i] = float(value)

    def response(self, target, *, tangent=False):
        self.set_target(target)
        self.options.Set(KM.ConstitutiveLaw.COMPUTE_STRESS, True)
        self.options.Set(KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR, tangent)
        self.law.CalculateMaterialResponseCauchy(self.parameters)
        return np.array(list(self.stress)), matrix(self.tangent, 5) if tangent else None

    def value(self, variable):
        return self.law.CalculateValue(self.parameters, variable)

    def history(self, *, committed=False):
        get = self.law.GetValue if committed else self.value
        return History(tensor_to_mandel(matrix(get(TENSOR), 3)), get(ALPHA), get(DISSIPATION))

    def accept(self):
        self.law.FinalizeMaterialResponseCauchy(self.parameters)


def elastic_matrix(E, nu):
    result = np.eye(5) * E / (2. * (1. + nu))
    result[:2, :2] = E / (1. - nu * nu) * np.array([[1., nu], [nu, 1.]])
    return result


def mises(stress):
    full = engineering_to_mandel(expand_engineering(stress, 0.), strain=False)
    return float(np.linalg.norm(PDEV @ full) * math.sqrt(1.5))


def absmax(values):
    return float(np.max(np.abs(values)))


def matrix_error(a, b, E):
    return float(np.linalg.norm(a - b) / max(np.linalg.norm(b), E * 1.e-12))


class Comparison:
    def __init__(self, evidence, material=S235):
        self.ev = evidence
        self.point = NativePoint(material)
        self.ref = Constrained3D(*material)
        self.material = material
        self.E, self.nu, self.fy = material
        self.De = elastic_matrix(self.E, self.nu)
        self.strain_scale = self.fy / self.E
        self.energy_scale = self.fy * self.strain_scale
        self.reset()

    def reset(self):
        self.point.reset()
        self.reference_history = History.virgin()
        self.native_history = History.virgin()
        self.last_stress = np.zeros(5)
        self.last_target = np.zeros(5)

    def compare(self, name, target, table, *, tangent=False, commit=False):
        limits = self.ev.limits
        oracle = self.ref.solve(target, self.reference_history, tangent=tangent)
        stress, C = self.point.response(target, tangent=tangent)
        native = self.point.history()
        q = self.point.value(VON_MISES)
        delta_alpha = native.alpha - self.native_history.alpha
        plastic = delta_alpha > 1.e-13 * self.strain_scale
        ep = mandel_to_tensor(native.plastic)
        ez = ep[2, 2] - self.nu * (stress[0] + stress[1]) / self.E
        full = engineering_to_mandel(expand_engineering(target, ez), strain=True)
        recovered = self.ref.elastic @ (full - native.plastic)
        stress_error = absmax(stress - oracle.retained_stress)
        ez_error = abs(ez - oracle.strain[2])
        plastic_error = absmax(native.plastic - oracle.history.plastic)
        alpha_error = abs(native.alpha - oracle.history.alpha)
        diss_error = abs(native.dissipation - oracle.history.dissipation)
        energy = self.point.value(KM.STRAIN_ENERGY)
        energy_error = abs(energy - oracle.energy)
        yield_error = abs(q - self.fy) if plastic else max(0., q - self.fy)
        previous = tensor_to_retained(mandel_to_tensor(self.native_history.plastic), strain=True)
        trial = self.last_stress + self.De @ (target - self.last_target)
        predictor_error = absmax(trial - self.De @ (target - previous))
        trace = abs(float(np.trace(ep)))
        increment = native.plastic - self.native_history.plastic
        stress_mandel = engineering_to_mandel(expand_engineering(stress, 0.), strain=False)
        expected = delta_alpha * (1.5 / self.fy) * (PDEV @ stress_mandel)
        flow = float(np.linalg.norm(increment - expected))
        alpha_flow = abs(math.sqrt(2. / 3.) * np.linalg.norm(increment) - delta_alpha)
        delta_diss = native.dissipation - self.native_history.dissipation
        diss_flow = abs(delta_diss - self.fy * delta_alpha)
        diss_tensor_work = abs(delta_diss - float(stress_mandel @ increment))
        angle = math.degrees(math.atan2(np.linalg.norm(increment / np.linalg.norm(increment) -
                     expected / np.linalg.norm(expected)),
                     np.linalg.norm(increment / np.linalg.norm(increment) + expected / np.linalg.norm(expected)))) * 2. \
            if plastic else None
        metrics = {
            "stress_scaled": stress_error / self.fy,
            "thickness_strain_scaled": ez_error / max(abs(oracle.strain[2]), self.strain_scale),
            "normal_stress_scaled": max(abs(recovered[2]), abs(oracle.stress[2])) / self.fy,
            "plastic_tensor_scaled": plastic_error / max(absmax(oracle.history.plastic), self.strain_scale),
            "alpha_scaled": alpha_error / max(oracle.history.alpha, self.strain_scale),
            "dissipation_scaled": diss_error / max(oracle.history.dissipation, self.energy_scale),
            "energy_scaled": energy_error / max(oracle.energy, self.energy_scale),
            "plastic_trace_absolute": trace,
            "plastic_trace_scaled": trace / max(self.strain_scale, absmax(native.plastic)),
            "flow_consistency_scaled": max(flow, alpha_flow) / max(self.strain_scale, delta_alpha),
            "yield_residual_scaled": yield_error / self.fy,
            "predictor_scaled": predictor_error / max(self.fy, absmax(trial)),
        }
        checks = all(value <= limits[key] for key, value in metrics.items())
        checks &= self.material != S235 or stress_error <= limits["stress_absolute_MPa"]
        checks &= absmax(recovered - stress_mandel) <= limits["normal_stress_scaled"] * self.fy
        checks &= max(diss_flow, diss_tensor_work) <= limits["dissipation_scaled"] * max(
            self.energy_scale, native.dissipation)
        status = "PASS" if checks else "FAIL"
        self.ev.add(table, case=name, **components("strain", target), **components("stress_MPa", stress),
                    **components("oracle_MPa", oracle.retained_stress), plastic=int(plastic),
                    stress_error_MPa=stress_error, stress_scaled=metrics["stress_scaled"], status=status)
        self.ev.add("thickness_constraint_checks", case=name, native_ezz=ez, oracle_ezz=oracle.strain[2],
                    ezz_error=ez_error, ezz_scaled=metrics["thickness_strain_scaled"],
                    reconstructed_sigma_zz=recovered[2], oracle_sigma_zz=oracle.stress[2],
                    sigma_zz_scaled=metrics["normal_stress_scaled"],
                    full_stress_recovery_error_MPa=absmax(recovered - stress_mandel),
                    status=status)
        self.ev.add("plastic_flow_checks", case=name, native_ep_mandel=cells(native.plastic),
                    oracle_ep_mandel=cells(oracle.history.plastic), ep_error=plastic_error,
                    ep_scaled=metrics["plastic_tensor_scaled"], trace=trace, trace_scaled=metrics["plastic_trace_scaled"],
                    flow_norm_error=flow, alpha_flow_error=alpha_flow, flow_scaled=metrics["flow_consistency_scaled"],
                    flow_angle_degrees=angle, yield_residual_MPa=yield_error, predictor_error_MPa=predictor_error,
                    predictor_scaled=metrics["predictor_scaled"], status=status)
        self.ev.add("energy_dissipation_checks", case=name, native_energy=energy, oracle_energy=oracle.energy,
                    energy_error=energy_error, energy_scaled=metrics["energy_scaled"],
                    native_dissipation=native.dissipation, oracle_dissipation=oracle.history.dissipation,
                    dissipation_error=diss_error, dissipation_scaled=metrics["dissipation_scaled"],
                    dissipation_flow_error=diss_flow, dissipation_tensor_work_error=diss_tensor_work,
                    native_alpha=native.alpha, oracle_alpha=oracle.history.alpha,
                    alpha_error=alpha_error, alpha_scaled=metrics["alpha_scaled"], status=status)
        for key, value in {**metrics, "stress_error_MPa": stress_error, "ezz_error": ez_error,
                           "plastic_error": plastic_error, "alpha_error": alpha_error,
                           "dissipation_error": diss_error, "energy_error": energy_error,
                           "dissipation_tensor_work_error": diss_tensor_work,
                           "normal_stress_MPa": max(abs(recovered[2]), abs(oracle.stress[2]))}.items():
            self.ev.track(key, name, value, target, self.material)

        if tangent:
            self.tangent(name, target, C, plastic, oracle)
        if commit:
            self.point.set_target(target)
            self.point.accept()
            committed = self.point.history(committed=True)
            self.ev.check("history_lifecycle_checks", name + "/trial_vs_commit",
                          max(absmax(committed.plastic - native.plastic), abs(committed.alpha - native.alpha),
                              abs(committed.dissipation - native.dissipation)), 0.)
            self.reference_history = oracle.history
            self.native_history = committed
            self.last_stress = stress
            self.last_target = np.asarray(target).copy()
        return stress, C, native, plastic, trial

    def tangent(self, name, target, C, plastic, oracle):
        limits = self.ev.limits
        schur = oracle.schur
        err = matrix_error(C, schur, self.E)
        sym = matrix_error(C, C.T, self.E)
        eigenvalues = np.linalg.eigvalsh(0.5 * (C + C.T)) / self.E
        ev_tol = limits["tangent_eigenvalue_over_E"]
        rank = int(np.count_nonzero(eigenvalues > ev_tol))
        active = "plastic" if plastic else "elastic"
        status = "PASS" if err <= limits["schur_relative"] and sym <= limits["tangent_symmetry_relative"] \
            and eigenvalues[0] >= -ev_tol and rank == 5 - int(plastic) else "FAIL"
        self.ev.add("tangent_schur_comparison", case=name, branch=active, native_matrix=cells(C),
                    schur_matrix=cells(schur), maximum_absolute_MPa=absmax(C - schur), relative_frobenius=err,
                    symmetry_relative=sym, eigenvalues_over_E=cells(eigenvalues), rank=rank, status=status)
        self.ev.track("schur_relative", name, err, target, self.material)

        directions = np.vstack((np.eye(5), np.array([[1., -2., 3., -4., 5.], [2., 3., -5., 7., -11.]])))
        directions /= np.linalg.norm(directions, axis=1)[:, None]
        best_matrix = math.inf
        best_direction = math.inf
        for relative_step in (1.e-3, 1.e-4, 1.e-5, 1.e-6):
            step = relative_step * self.strain_scale
            derivatives = []
            accepted = []
            for i, direction in enumerate(directions):
                plus, _ = self.point.response(target + step * direction)
                plus_active = self.point.value(ALPHA) > self.native_history.alpha
                minus, _ = self.point.response(target - step * direction)
                minus_active = self.point.value(ALPHA) > self.native_history.alpha
                valid = plus_active == minus_active == plastic
                accepted.append(valid)
                derivatives.append((plus - minus) / (2. * step))
                self.ev.add("tangent_branch_coverage", case=name, relative_step=relative_step,
                            direction=i + 1, target_branch=active, plus_plastic=int(plus_active),
                            minus_plastic=int(minus_active), accepted=int(valid),
                            classification="smooth" if valid else "yield_transition")
            full = all(accepted[:5])
            fd = np.column_stack(derivatives[:5])
            fd_error = matrix_error(fd, C, self.E) if full else None
            directional = [matrix_error(derivatives[i], C @ directions[i], self.E)
                           for i in (5, 6) if accepted[i]]
            direction_error = max(directional) if len(directional) == 2 else None
            if full and direction_error is not None:
                best_matrix = min(best_matrix, fd_error)
                best_direction = min(best_direction, direction_error)
            self.ev.add("tangent_fd_comparison", case=name, branch=active, relative_step=relative_step,
                        accepted_columns=sum(accepted[:5]), accepted_mixed_directions=sum(accepted[5:]),
                        fd_matrix=cells(fd) if full else None,
                        maximum_absolute_MPa=absmax(fd - C) if full else None,
                        relative_frobenius=fd_error, mixed_direction_relative=direction_error,
                        classification="smooth" if full else "yield_transition")
        self.ev.add("smooth_tangent_acceptance", case=name, branch=active,
                    best_relative_frobenius=best_matrix, best_mixed_direction_relative=best_direction,
                    status="PASS" if max(best_matrix, best_direction) <= limits["smooth_fd_relative"] else "FAIL")
        if math.isfinite(best_matrix):
            self.ev.track("smooth_fd_relative", name, best_matrix, target, self.material)
        if math.isfinite(best_direction):
            self.ev.track("mixed_fd_relative", name, best_direction, target, self.material)


def convention_checks(ev):
    for i, basis in enumerate(np.eye(5)):
        strain = engineering_to_mandel(expand_engineering(basis, .25), strain=True)
        stress = engineering_to_mandel(expand_engineering(basis, 0.), strain=False)
        eps = mandel_to_tensor(strain)
        sig = mandel_to_tensor(stress)
        index = ((0, 0), (1, 1), (0, 1), (1, 2), (0, 2))[i]
        for label, error in (
            ("strain_mandel_roundtrip", absmax(tensor_to_mandel(eps) - strain)),
            ("stress_mandel_roundtrip", absmax(tensor_to_mandel(sig) - stress)),
            ("strain_six_roundtrip", absmax(mandel_to_engineering(strain, strain=True)
                                         - expand_engineering(basis, .25))),
            ("stress_six_roundtrip", absmax(mandel_to_engineering(stress, strain=False)
                                         - expand_engineering(basis, 0.))),
            ("retained_strain_roundtrip", absmax(tensor_to_retained(eps, strain=True) - basis)),
            ("retained_stress_roundtrip", absmax(tensor_to_retained(sig, strain=False) - basis)),
            ("true_strain_entry", abs(eps[index] - (1. if i < 2 else .5))),
            ("true_stress_entry", abs(sig[index] - 1.)),
            ("zz_insert", abs(eps[2, 2] - .25)),
            ("work_conjugacy", abs(float(np.sum(sig * eps)) - float(basis @ basis))),
        ):
            ev.check("component_convention_checks", f"{COMPONENTS[i]}/{label}", error, 2.e-15)
    mixed_strain = np.array([3., 1., -2., 7., -4.])
    mixed_stress = np.array([-5., 8., 2., 4., 1.])
    error = abs(float(np.sum(retained_to_tensor(mixed_strain, strain=True, zz=13.) *
                             retained_to_tensor(mixed_stress, strain=False)) - mixed_stress @ mixed_strain))
    ev.check("component_convention_checks", "mixed_work", error, 1.e-13)


def gallery(ev):
    c = Comparison(ev)
    s = c.strain_scale
    for i, target in enumerate(np.vstack((np.eye(5), [1., -2., 3., -4., 5.])) * s * .06):
        case = f"elastic/{i}"
        stress, C, _, _, _ = c.compare(case, target, "elastic_comparison", tangent=True)
        ev.check("gallery_checks", case + "/elastic_matrix", absmax(C - c.De) / c.E,
                 ev.limits["elastic_matrix_over_E"])
        ev.check("gallery_checks", case + "/elastic_stress", absmax(stress - c.De @ target), 1.e-10)

    G = c.De[2, 2]
    tau_y = c.fy / math.sqrt(3.)
    gamma_y = tau_y / G
    pure_levels = [.25, .75, 1., 1.5, 2., 2.5, 2., .9, .2, -.8, -1.5, -2.5, -1.7, 1.]
    for axis in (3, 4):
        c.reset()
        tau = previous = 0.
        for i, level in enumerate(pure_levels):
            gamma = level * gamma_y
            target = np.eye(5)[axis] * gamma
            case = f"pure_{COMPONENTS[axis]}/{i:02}"
            stress, _, native, _, _ = c.compare(case, target, "pure_shear_comparison",
                                                tangent=i in (1, 4, 6, 9), commit=True)
            tau = float(np.clip(tau + G * (gamma - previous), -tau_y, tau_y))
            ep = np.zeros(6)
            ep[axis + 1] = (gamma - tau / G) / math.sqrt(2.)
            ev.check("gallery_checks", case + "/stress", absmax(stress - np.eye(5)[axis] * tau), 1.e-9)
            ev.check("gallery_checks", case + "/plastic_tensor", absmax(native.plastic - ep), 1.e-13)
            previous = gamma

    for j, angle in enumerate(np.linspace(0., 2. * math.pi, 33)):
        c.reset()
        target = gamma_y * 3. * np.array([0., 0., 0., math.cos(angle), math.sin(angle)])
        case = f"locus/{j:02}"
        stress, _, _, _, _ = c.compare(case, target, "mixed_loading_comparison", tangent=j == 5)
        ev.check("gallery_checks", case + "/radius", abs(float(np.linalg.norm(stress[3:])) - tau_y), 1.e-9)
    c.reset()
    for i, xy in enumerate(((.2, .4), (1., 1.), (1.7, 1.7), (2., .6), (-.8, 2.8), (-3., -1.), (1., .7))):
        case = f"combined_shear/{i:02}"
        c.compare(case, np.array([0., 0., 0., *xy]) * gamma_y, "mixed_loading_comparison",
                  tangent=i in (2, 4), commit=True)
    c.reset()
    for i, shear in enumerate((0., .1, .2, .5, .8, 1.5, 2.5, 3.5)):
        c.compare(f"normal_shear_interaction/{i:02}", np.array([.78, -.10, 0., shear, -.3 * shear]) * s,
                  "mixed_loading_comparison", tangent=i in (0, 5), commit=True)

    history = np.array([[.09, -.04, .03, -.06, .02], [2.4, .4, 1.1, 2., -.7],
                        [2.3, .38, 1.02, 1.85, -.64], [-1.7, 1.3, -1.5, .8, 2.1],
                        [-1.58, 1.29, -1.43, .73, 2.03], [2.6, 1.1, -2.0, -1.7, .8],
                        [1.1, -.9, 2., 2.4, -2.1], [-1.3, -.8, -1.7, .6, 1.5],
                        [3.1, 2.3, -.5, -2.1, -1.]]) * s
    c.reset()
    prior_flow = None
    nonradial = []
    for i, target in enumerate(history):
        before = c.native_history
        case = f"nonproportional/{i:02}"
        stress, C, after, plastic, trial = c.compare(case, target, "mixed_loading_comparison",
                                                     tangent=True, commit=True)
        if plastic:
            increment = after.plastic - before.plastic
            radial = c.fy / mises(trial) * trial
            angle = None if prior_flow is None else math.degrees(math.acos(float(np.clip(
                (increment @ prior_flow) / (np.linalg.norm(increment) * np.linalg.norm(prior_flow)), -1., 1.))))
            nonradial.append((absmax(stress - radial), angle))
            ev.add("nonproportional_checks", case=case, radial_scaling_difference_MPa=nonradial[-1][0],
                   flow_angle_degrees=angle, normal_shear_coupling_MPa=absmax(C[:2, 2:]),
                   shear_cross_coupling_MPa=absmax(C[2:, 2:] - np.diag(np.diag(C[2:, 2:]))))
            prior_flow = increment
    ev.check("gallery_checks", "required_nonradial_difference_MPa",
             max(0., 1. - max(delta for delta, _ in nonradial)), 0.)
    ev.check("gallery_checks", "required_reorientation_degrees",
             max(0., 45. - max(angle for _, angle in nonradial if angle is not None)), 0.)
    return history


def yield_transition(ev):
    point = NativePoint()
    E, nu, fy = S235
    G = E / (2. * (1. + nu))
    gamma_y = fy / (math.sqrt(3.) * G)
    target = np.array([0., 0., 0., gamma_y, 0.])
    point.response(target)
    alpha_target = point.value(ALPHA)
    for relative_step in (1.e-3, 1.e-4, 1.e-5, 1.e-6):
        direction = np.eye(5)[3]
        step = relative_step * fy / E
        point.response(target + step * direction)
        plus_active = point.value(ALPHA) > 0.
        point.response(target - step * direction)
        minus_active = point.value(ALPHA) > 0.
        ev.add("tangent_branch_coverage", case="pure_yz_first_yield", relative_step=relative_step,
               direction=4, target_branch="at_yield", plus_plastic=int(plus_active),
               minus_plastic=int(minus_active), accepted=0, classification="yield_transition")
        ev.check("gallery_checks", f"first_yield_transition/{relative_step}",
                 0. if plus_active and not minus_active and alpha_target == 0. else 1., 0.)


def covariance(ev, history):
    E, _, fy = S235
    for angle in (.19, -.63, 1.17, math.pi / 2.):
        rotation, strain_rotation, stress_rotation = rotation_operators(angle)
        ev.check("component_convention_checks", f"rotation/{angle}/work_matrix",
                 absmax(stress_rotation.T @ strain_rotation - np.eye(5)), 2.e-15)
        reference, rotated = NativePoint(), NativePoint()
        for i, target in enumerate(history):
            sa, Ca = reference.response(target, tangent=True)
            sb, Cb = rotated.response(strain_rotation @ target, tangent=True)
            qa, qb = reference.value(VON_MISES), rotated.value(VON_MISES)
            ua, ub = reference.value(KM.STRAIN_ENERGY), rotated.value(KM.STRAIN_ENERGY)
            reference.accept()
            rotated.accept()
            a, b = reference.history(committed=True), rotated.history(committed=True)
            plastic = rotation @ mandel_to_tensor(a.plastic) @ rotation.T
            errors = {
                "stress_MPa": absmax(sb - stress_rotation @ sa),
                "plastic_strain": absmax(b.plastic - tensor_to_mandel(plastic)),
                "alpha": abs(a.alpha - b.alpha), "dissipation": abs(a.dissipation - b.dissipation),
                "q_MPa": abs(qa - qb), "energy": abs(ua - ub),
                "tangent_MPa": absmax(Cb - stress_rotation @ Ca @ stress_rotation.T),
            }
            scales = (fy, fy / E, fy / E, fy * fy / E, fy, fy * fy / E, E)
            error = max(value / scale for value, scale in zip(errors.values(), scales, strict=True))
            ev.add("covariance_checks", case=f"{angle}/{i}", **errors, maximum_scaled=error,
                   status="PASS" if error <= ev.limits["covariance_scaled"] else "FAIL")


def subspace(ev, history):
    E, nu, fy = S235
    old, new = MaterialPoint("projected"), NativePoint()
    for i, increment in enumerate(history):
        target = np.array([*increment[:3], 0., 0.])
        a, A = old.evaluate(target[:3], commit=True)
        b, B = new.response(target, tangent=True)
        new.accept()
        old_history = mandel_to_tensor(new.history(committed=True).plastic)
        ep = matrix(old.law.GetValue(TENSOR), 3)
        alpha = abs(new.law.GetValue(ALPHA) - old.law.GetValue(ALPHA))
        diss = abs(new.law.GetValue(DISSIPATION) - old.law.GetValue(DISSIPATION))
        stress, tangent, plastic = absmax(b[:3] - a), absmax(B[:3, :3] - A), absmax(old_history - ep)
        scaled = max(stress / fy, tangent / E, plastic * E / fy, alpha * E / fy, diss * E / fy**2)
        transverse = absmax(b[3:])
        active = new.law.GetValue(CORRECTIONS) > 0
        G = E / (2. * (1. + nu))
        ok = scaled <= ev.limits["subspace_scaled"] and transverse == 0.
        if active:
            ok &= B[3, 3] < G and B[4, 4] < G
        ev.add("three_component_subspace_comparison", case=i, stress_MPa=stress, tangent_MPa=tangent,
               plastic_strain=plastic, alpha_error=alpha, dissipation_error=diss, maximum_scaled=scaled,
               transverse_stress_MPa=transverse, yz_tangent_MPa=B[3, 3], xz_tangent_MPa=B[4, 4],
               elastic_G_MPa=G, plastic=int(active), status="PASS" if ok else "FAIL")


def run_campaigns(ev, nvirgin, npaths, nsteps, nroots):
    seed = np.random.SeedSequence(SEED)
    virgin_rng, path_rng, root_rng = (np.random.Generator(np.random.PCG64(s)) for s in seed.spawn(3))
    c = Comparison(ev)
    virgin = virgin_rng.normal(0., .004, (nvirgin, 5))
    increments = path_rng.normal(0., .0002, (npaths, nsteps, 5))
    for i, target in enumerate(virgin):
        c.compare(f"virgin/{i:05}", target, "virgin_state_comparison", tangent=i % 401 == 0)
    for path, increments_on_path in enumerate(increments):
        c.reset()
        for i, target in enumerate(np.cumsum(increments_on_path, axis=0)):
            c.compare(f"incremental/{path:02}/{i:03}", target, "incremental_state_comparison",
                      tangent=i in (1, nsteps // 2, nsteps - 1), commit=True)

    c.reset()
    a = c.E / (3. * (1. - c.nu))
    b = c.E / (1. + c.nu)
    directions = root_rng.normal(size=(nroots, 5))
    directions[::100] = [1., 1., 0., 0., 0.]
    directions[1::100] = [0., 0., 0., 0., 1.]
    amplitudes = np.geomspace(1.0001, 1000., nroots)
    histogram = Counter()
    for i, (direction, amplitude) in enumerate(zip(directions, amplitudes, strict=True)):
        target = direction * (amplitude * c.fy / mises(c.De @ direction))
        trial = c.De @ target
        m = 0.5 * (trial[0] + trial[1])
        d = 0.5 * (trial[0] - trial[1])
        dev2 = 3. * (d * d + trial[2:] @ trial[2:])
        q_trial = mises(trial)
        lower, upper = ((q_trial / c.fy - 1.) / stiffness for stiffness in (b, a))

        def residual(kappa):
            return (m / (1. + a * kappa) / c.fy)**2 + dev2 / ((1. + b * kappa) * c.fy)**2 - 1.

        case = f"root/{i:05}"
        stress, _ = c.point.response(target)
        kappa = 1.5 * c.point.value(ALPHA) / c.fy
        corrections = c.point.value(CORRECTIONS)
        yield_error = abs(c.point.value(VON_MISES) - c.fy)
        bracket_guard = 1.e-12 * max(1. / b, upper)
        f_lower, f_upper = residual(lower), residual(upper)
        ok = lower - bracket_guard <= kappa <= upper + bracket_guard and 0 <= corrections <= 16
        ok &= f_lower >= -3.e-14 and f_upper <= 3.e-14 and abs(residual(kappa)) <= 1.01e-12
        oracle = c.ref.solve(target, c.reference_history)
        oracle_error = absmax(stress - oracle.retained_stress)
        ok &= oracle_error <= ev.limits["stress_absolute_MPa"] and oracle_error / c.fy <= ev.limits["stress_scaled"]
        ev.add("root_bracket_checks", case=case, **components("strain", target), amplitude=amplitude,
               qtrial_MPa=q_trial, lower=lower, upper=upper, inferred_kappa=kappa, f_lower_normalized=f_lower,
               f_upper_normalized=f_upper, f_final_normalized=residual(kappa), corrections=corrections,
               yield_error_MPa=yield_error, oracle_error_MPa=oracle_error, status="PASS" if ok else "FAIL")
        for key, value in (("root_yield_error_MPa", yield_error), ("root_oracle_error_MPa", oracle_error)):
            ev.track(key, case, value, target, c.material)
        histogram[corrections] += 1
    for count, frequency in sorted(histogram.items()):
        ev.add("root_iteration_statistics", corrections=count, frequency=frequency, proportion=frequency / nroots)
    return dict(nvirgin=nvirgin, npaths=npaths, nsteps=nsteps, nroots=nroots,
                maximum_corrections=max(histogram), histogram=dict(sorted(histogram.items())))


def parameter_sweep(ev):
    for group, material in enumerate(((71000., .33, 330.), (4500., 0., .4), (365000., -.4, 50.),
                                      (11000., -.85, 1000.), (36000., .49, 1.),
                                      (230000., .49999, 150.), (210000., .4999999, 235.))):
        c = Comparison(ev, material)
        for i, direction in enumerate(([-.03, .04, .05, -.10, .03], [3., 2., 1., .6, -.2],
                                       [.8, -.3, -.2, -2., .9], [-3., .3, -.9, 2., -.1])):
            target = np.asarray(direction) * c.strain_scale
            previous_trial = c.last_stress + c.De @ (target - c.last_target)
            alpha = c.native_history.alpha
            stress, _, history, plastic, _ = c.compare(f"parameter/{group}/{i}", target, "parameter_comparison",
                                                       tangent=True, commit=True)
            kappa = 1.5 * (history.alpha - alpha) / c.fy
            distance = max(0., mises(previous_trial) / c.fy - 1.)
            a, b = c.E / (3. * (1. - c.nu)), c.E / (1. + c.nu)
            lower, upper = distance / b, distance / a
            guard = 1.e-12 * max(1. / b, upper)
            bracket = lower - guard <= kappa <= upper + guard
            yield_error = abs(mises(stress) - c.fy) if plastic else max(0., mises(stress) - c.fy)
            ev.add("parameter_sweep", case=f"{group}/{i}", E=c.E, nu=c.nu, fy=c.fy, lower=lower, upper=upper,
                   inferred_kappa=kappa, yield_error_MPa=yield_error, oracle="constrained_3D",
                   status="PASS" if bracket and yield_error / c.fy <= ev.limits["yield_residual_scaled"] else "FAIL")
    material = (S235[0], math.nextafter(.5, 0.), S235[2])
    point = NativePoint(material)
    E, nu, fy = material
    G = E / (2. * (1. + nu))
    target = np.array([0., 0., 0., 3. * fy / (math.sqrt(3.) * G), 0.])
    stress, C = point.response(target, tangent=True)
    exact = np.array([0., 0., 0., fy / math.sqrt(3.), 0.])
    kappa = 1.5 * point.value(ALPHA) / fy
    lower = 2. / (2. * G)
    upper = 2. / (E / (3. * (1. - nu)))
    ev.add("parameter_sweep", case="nearest_compressible", E=E, nu=nu, fy=fy, lower=lower, upper=upper,
           inferred_kappa=kappa, yield_error_MPa=abs(mises(stress) - fy), oracle="exact_pure_yz",
           status="PASS" if absmax(stress - exact) / fy <= 1.e-12 and abs(C[3, 3]) / E <= 1.e-12 and
           lower - 1.e-17 <= kappa <= upper + 1.e-17 else "FAIL")


def metadata():
    stage = Path(os.environ["TASK07A_STAGE"]).resolve()
    install = Path(os.environ["KRATOS_INSTALL"]).resolve()
    source = Path(os.environ["KRATOS_SOURCE"]).resolve()
    mapped = {}
    for line in Path("/proc/self/maps").read_text().splitlines():
        path = Path(line.split()[-1])
        if path.name.startswith(("libKratos", "KratosShellConstitutiveLawsApplication.")):
            mapped[path.name] = str(path)
    for name in ("libKratosShellConstitutiveLawsCore.so", Path(binding.__file__).name):
        if Path(mapped[name]).parent != stage:
            raise RuntimeError(f"Expected staged application library: {mapped[name]}")
    core = Path(mapped["libKratosCore.so"])
    if core != install / "libs/libKratosCore.so" or digest(core) != STOCK_CORE or os.environ.get("LD_PRELOAD"):
        raise RuntimeError("The campaign must use the pinned stock Core")
    point = NativePoint()
    features = KM.ConstitutiveLawFeatures()
    point.law.GetLawFeatures(features)
    response, tangent = point.response(np.zeros(5), tangent=True)
    if point.law.Info() != NAME or point.law.GetStrainSize() != 5 or point.law.WorkingSpaceDimension() != 3:
        raise RuntimeError("Registered law does not match the five-component contract")
    before = ("NormalElasticNoTensionPlaneStressLaw", "PlaneStressJ2ElastoPlasticLaw", "PlaneStressJ2ProjectedLaw")
    for name in before:
        assert KM.ConstitutiveLaw().Create(KM.Parameters(json.dumps({"name": name}))).Info() == name
    before_files = [install / "libs" / name for name in sorted(mapped) if (install / "libs" / name).exists()]
    recorded = {
        "revision": subprocess.check_output(["git", "-C", source, "rev-parse", "HEAD"], text=True).strip(),
        "upstream_source_status": subprocess.check_output(["git", "-C", source, "status", "--short"], text=True),
        "repository_head": subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
        "build_type": "Release",
        "compiler": subprocess.check_output(["g++-13", "--version"], text=True).splitlines()[0],
        "flags": "-O3 -DNDEBUG -std=c++20 -fPIC -fopenmp -funroll-loops (exact commands in build.log)",
        "python": sys.version,
        "numpy": np.__version__,
        "cpu": next(line.split(":")[-1].strip() for line in Path("/proc/cpuinfo").read_text().splitlines()
                    if line.startswith("model name")),
        "affinity": sorted(os.sched_getaffinity(0)),
        "threads": {k: os.environ[k] for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")},
        "loaded_libraries": {path: digest(Path(path)) for path in sorted(mapped.values())},
        "baseline_libraries": {str(path): digest(path) for path in before_files},
        "existing_staging_application_laws_verified": before,
        "new_law": point.law.Info(),
        "python_constructor": SCL.PlaneStressJ2Projected5DLaw().Info(),
        "vector_size": point.law.GetStrainSize(),
        "feature_size": features.GetStrainSize(),
        "space_dimension": features.GetSpaceDimension(),
        "stress_shape": response.shape,
        "tangent_shape": tangent.shape,
        "component_order": COMPONENTS,
        "archive": {"status": "UNAVAILABLE", "name": "radial_return_J2_v1.1(1).zip",
                    "reason": "Absent from workspace, attachment directory and WSL home search."},
        "generator": {"name": "numpy PCG64, three child SeedSequence streams", "seed": SEED,
                      "virgin": "Normal(0, .004) on all five entries",
                      "incremental": "Independent paths of Normal(0, .0002) increments per entry",
                      "root": "Gaussian directions plus equibiaxial and pure xz controls, normalized by trial q/fy",
                      "distribution": "New native workloads, independent of the unavailable manuscript archive."},
    }
    assert recorded["revision"] == REVISION
    return recorded


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--acceptance", type=Path, default=Path("results/five_component_qualification/acceptance_metrics.json"))
    parser.add_argument("--quick", action="store_true")
    args = parser.parse_args()
    ev = Evidence(args.out, args.acceptance)
    try:
        provenance = metadata()
        json_file(args.out / "metadata.json", provenance)
        convention_checks(ev)
        history = gallery(ev)
        yield_transition(ev)
        covariance(ev, history)
        subspace(ev, history)
        parameter_sweep(ev)
        counts = run_campaigns(ev, *(100, 2, 20, 200) if args.quick else (20000, 50, 200, 50000))
    finally:
        ev.close()
    tables = {name: dict(rows=table.count, failed=table.failures) for name, table in ev.tables.items()}
    provenance["deterministic_input_and_result_hashes"] = {
        f"{name}.csv": digest(args.out / f"{name}.csv") for name in (
            "virgin_state_comparison", "incremental_state_comparison", "root_bracket_checks")
    }
    json_file(args.out / "metadata.json", provenance)
    passed = all(row["failed"] == 0 for row in tables.values())
    json_file(args.out / "worst_case_reproducers.json", ev.worst)
    json_file(args.out / "summary.json", dict(status="PASS" if passed else "FAIL", counts=counts, tables=tables))
    print(json.dumps(dict(campaign=counts, failures={k: v for k, v in tables.items() if v["failed"]}), indent=2))
    if not passed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
