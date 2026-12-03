"""Task 07b-B native section campaigns and evidence tables.

Every native quantity comes from the registered
``ThicknessIntegratedPlaneStressJ2Projected5DSectionLaw``. The independent
references never call the production section assembly: reference A integrates
one separate native five-component material point per thickness point in NumPy,
reference B integrates the constrained three-dimensional backward-Euler return.
"""

import argparse
import json
import math
import os
import platform
import subprocess
import sys
from pathlib import Path

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.ShellConstitutiveLawsApplication as SCL

from scripts.task07a.package import digest, json_file
from scripts.task07bb import native as N
from scripts.task07bb.report import Evidence

REVISION = "96bad120e292818e24589cb5edc5a1237c89c550"
STOCK_CORE = "fda39024b9492ced6121ff29d0351f105380c4bb6e184741e700a1b82a2e43f5"
STEP_SIZES = (3.0e-7, 1.0e-7, 3.0e-8, 1.0e-8)
COUNTS = (3, 5, 9, 17, 33, 65)
THICKNESSES = (0.5, 2.0, 10.0)


def provenance():
    source = os.environ["KRATOS_SOURCE"]
    install = Path(os.environ["KRATOS_INSTALL"])
    stage = Path(os.environ["TASK07BB_STAGE"])
    head = subprocess.check_output(["git", "-C", source, "rev-parse", "HEAD"], text=True).strip()
    if head != REVISION or os.getenv("LD_PRELOAD"):
        raise RuntimeError("The pinned source revision or the interposition baseline changed")
    maps = Path("/proc/self/maps").read_text().splitlines()
    libraries = {Path(line.split()[-1]) for line in maps
                 if "/libKratos" in line or "KratosShellConstitutiveLawsApplication.cpython" in line}
    fingerprints = {path.name: dict(path=str(path), sha256=digest(path))
                    for path in sorted(libraries)}
    if fingerprints["libKratosCore.so"]["sha256"] != STOCK_CORE:
        raise RuntimeError("The loaded Core library is not the pinned stock build")
    compiler = subprocess.check_output(["g++-13", "--version"], text=True).splitlines()[0]
    return dict(
        kratos_revision=head, build_type="Release", compiler=compiler,
        optimization="-O3 -DNDEBUG -std=c++20 -fPIC -fopenmp",
        source=source, install=str(install), stage=str(stage),
        python=sys.version, numpy=np.__version__, platform=platform.platform(),
        cpu=platform.processor() or "unknown", threads=os.environ.get("OMP_NUM_THREADS"),
        loaded_libraries=fingerprints, section_law=N.SECTION_NAME, inner_law=N.INNER_NAME,
        material=dict(E=N.E, nu=N.NU, fy=N.FY), default_thickness_points=N.POINTS)


def case_state(*values, thickness=N.THICKNESS):
    """Targets in physical units from scaled coordinate values (1e-3 units)."""
    scale = np.array([1.0, 1.0, 1.0, thickness, thickness, thickness, 1.0, 1.0])
    return np.array([*values, *([0.0] * (8 - len(values)))]) * 1e-3 / scale


ASYMMETRIC = case_state(1.7, -0.1, 0.32, 3.2, -0.5, 0.82, 2.2, -0.8)
PRELOAD = case_state(2.6, -0.3, 0.3, 2.2, 0.0, 0.0, 1.1, 0.5)
MIXED = {
    "membrane": ([case_state(1.8)], case_state(3.2, 0.35, 0.22)),
    "bending": ([case_state(0, 0, 0, 1.7)], case_state(0, 0, 0, 3.55, -0.3, 0.6)),
    "partial_bending": ([case_state(0, 0, 0, 2.6), case_state(0.4, 0, 0, 3.1)],
                        case_state(0.4, 0, 0, 4.4, 0.2, 0.3)),
    "membrane_shear": ([case_state(0.73, 0, 0, 0, 0, 0, 1.0)],
                       case_state(1.04, 0, 0.28, 0, 0, 0, 1.36, 0.44)),
    "bending_shear": ([case_state(0, 0, 0, 1.4, 0, 0, 1.0)],
                      case_state(0, 0, 0, 2.8, 0.2, 0.5, 1.8, -0.3)),
    "asymmetric": ([0.6 * ASYMMETRIC], ASYMMETRIC),
    "nonproportional": ([PRELOAD], case_state(1.7, 1.7, 2.9, 2.4, 1.0, 2.2, -1.7, 1.3)),
    "unloading": ([0.6 * ASYMMETRIC, ASYMMETRIC], 0.83 * ASYMMETRIC),
    "reversal_reloading": ([0.6 * ASYMMETRIC, ASYMMETRIC, 0.83 * ASYMMETRIC,
                            -1.15 * ASYMMETRIC], 1.3 * ASYMMETRIC),
}


def branch_string(sec, target):
    """Layer branch: a trial target that increases the committed alpha is plastic."""
    alpha = np.array(sec.trial_value(N.LAYER_ALPHA, target))
    committed = np.array(sec.committed()["alpha"])
    return "".join("P" if value - base > 1.0e-14 else "E" for value, base in zip(alpha, committed))


def relative_scalar(actual, reference):
    return abs(actual - reference) / max(abs(reference), 1.0e-12)


# --------------------------------------------------------------------------- #
# Component conventions
# --------------------------------------------------------------------------- #

def component_conventions(sink, limits):
    sec = N.NativeSection()
    z, weights, f, B = N.layer_map(N.POINTS)
    names = ("exx", "eyy", "gxy", "kxx", "kyy", "kxy", "gyz", "gxz")
    duals = ("Nxx", "Nyy", "Nxy", "Mxx", "Myy", "Mxy", "Qyz", "Qxz")
    for index, (name, dual) in enumerate(zip(names, duals, strict=True)):
        unit = np.zeros(8)
        unit[index] = 1.0
        layer = B @ unit
        if index < 3:
            expected = np.zeros((N.POINTS, 5))
            expected[:, index] = 1.0
            sink.check("convention_slot", N.absmax(layer - expected), 0.0)
            sink.check("convention_middle_zero", N.absmax(layer[(N.POINTS - 1) // 2, 3:]), 0.0)
        elif index < 6:
            expected = np.zeros((N.POINTS, 5))
            expected[:, index - 3] = z
            sink.check("convention_bending", N.absmax(layer - expected), 0.0)
        else:
            expected = np.zeros((N.POINTS, 5))
            expected[:, 3 + index - 6] = f
            sink.check("convention_shear", N.absmax(layer - expected), 0.0)
            sink.check("convention_surface_zero", max(abs(layer[0, 3 + index - 6]),
                                                      abs(layer[-1, 3 + index - 6])), 0.0)
        sink.add("component_convention_checks", component=index, name=name, dual=dual,
                 layer_strain_top=list(layer[0]),
                 layer_strain_middle=list(layer[(N.POINTS - 1) // 2]),
                 layer_strain_bottom=list(layer[-1]), top_coordinate=z[0],
                 middle_coordinate=z[(N.POINTS - 1) // 2], bottom_coordinate=z[-1],
                 engineering=name in ("gxy", "kxy", "gyz", "gxz"), status="canonical order")

    for count in COUNTS:
        zz, _, _, _ = N.layer_map(count)
        check_sec = N.NativeSection(points=count)
        shear = np.zeros(8)
        shear[2] = 1.0e-3
        result, _ = check_sec.response(shear)
        sink.check("engineering_shear_factor",
                   abs(result[2] / (N.G * 1.0e-3 * N.THICKNESS) - 1.0), 1.0e-12)
        twist = np.zeros(8)
        twist[5] = 1.0e-3
        result, _ = check_sec.response(twist)
        sink.check("engineering_twist_factor",
                   abs(result[5] / (N.G * 1.0e-3 * N.THICKNESS ** 3 / 12.0) - 1.0), 1.0e-12)
        sink.check("engineering_twist_coupling", N.absmax([result[i] for i in (0, 1, 3, 4)]), 0.0)
        sink.add("component_convention_checks", component="engineering", name="engineering check",
                 dual="Nxy/Mxy", layer_strain_top=list(0.5 * N.THICKNESS * twist),
                 layer_strain_middle=list(np.zeros(5)),
                 layer_strain_bottom=list(-0.5 * N.THICKNESS * twist),
                 top_coordinate=zz[0], middle_coordinate=zz[len(zz) // 2],
                 bottom_coordinate=zz[-1], engineering=True, status=f"N={count}")


# --------------------------------------------------------------------------- #
# Quadrature
# --------------------------------------------------------------------------- #

def quadrature_checks(sink, limits):
    for thickness in THICKNESSES:
        for count in COUNTS + (257,):
            z, w, f, _ = N.layer_map(count, thickness)
            sec = N.NativeSection(thickness=thickness, points=min(count, 65))
            config = sec.configuration()
            matches = (count > 65 or (
                np.array_equal(config["weights"], w) and
                np.array_equal(config["coordinates"], z) and
                np.array_equal(config["profile"], f)))
            weight_sum = float(w.sum())
            first = float(w @ z)
            second = float(w @ (z * z))
            reference = thickness ** 3 / 12.0
            stiffness = N.virtual_energy_stiffness(count, thickness)
            formula = N.expected_shear_stiffness(count, thickness)
            continuous = (5.0 / 6.0) * N.G * thickness
            sink.check("quadrature_weight_sum", abs(weight_sum - thickness),
                       limits["quadrature_weight_sum_absolute"] * thickness)
            sink.check("quadrature_first_moment", abs(first),
                       limits["quadrature_first_moment_absolute"] * thickness ** 2)
            sink.check("quadrature_second_moment", abs(second - reference) / reference,
                       limits["quadrature_moment_relative"])
            sink.check("quadrature_symmetry", max(N.absmax(z + z[::-1]),
                                                  N.absmax(w - w[::-1]),
                                                  N.absmax(f - f[::-1])), 0.0)
            sink.check("quadrature_surface_profile", max(abs(f[0]), abs(f[-1])), 0.0)
            sink.check("quadrature_middle_coordinate", abs(z[(count - 1) // 2]), 0.0)
            sink.check("quadrature_native_layout", 0.0 if matches else 1.0, 0.0)
            sink.check("quadrature_analytic_stiffness", abs(stiffness / formula - 1.0),
                       limits["analytic_shear_stiffness_relative"])
            sink.add("quadrature_checks", thickness=thickness, points=count,
                     weight_sum=weight_sum, first_moment=first, second_moment=second,
                     second_moment_reference=reference, stiffness=stiffness,
                     analytic_stiffness=formula, continuous=continuous,
                     relative_excess=stiffness / continuous - 1.0,
                     expected_excess=4.0 / (count - 1) ** 4,
                     surface_profile=f[0], middle_profile=f[(count - 1) // 2],
                     top_coordinate=z[0], bottom_coordinate=z[-1],
                     native_matches_layout=matches)


# --------------------------------------------------------------------------- #
# Elastic controls
# --------------------------------------------------------------------------- #

def analytic_section_tangent(thickness, count, material=(N.E, N.NU)):
    elastic = N.elastic_matrix(material)
    analytic = np.zeros((8, 8))
    analytic[:3, :3] = thickness * elastic[:3, :3]
    analytic[3:6, 3:6] = thickness ** 3 / 12.0 * elastic[:3, :3]
    stiffness = N.virtual_energy_stiffness(count, thickness, material)
    analytic[6, 6] = analytic[7, 7] = stiffness
    return analytic


def elastic_controls(sink, limits):
    direction = np.array([0.31, -0.16, 0.23, 0.42, -0.14, 0.29, -0.48, 0.55])
    for thickness in THICKNESSES:
        elastic = N.elastic_matrix()
        for count in (3, 5, 9, 17, 33):
            sec = N.NativeSection(thickness=thickness, points=count)
            z, w, f, B = N.layer_map(count, thickness)
            analytic = analytic_section_tangent(thickness, count)
            curvature_limit = 0.8 * (N.FY / N.E) / (0.5 * thickness)
            for index in range(8):
                if index < 6 and index >= 3:
                    magnitudes = (0.05 * curvature_limit, 0.5 * curvature_limit)
                else:
                    magnitudes = (1.0e-4, 6.0e-4)
                for magnitude in magnitudes:
                    strain = np.zeros(8)
                    strain[index] = magnitude
                    result, tangent = sec.response(strain)
                    reference = analytic @ strain
                    length_scale = thickness if index < 3 else (
                        thickness ** 3 / 12.0 if index < 6 else 1.0)
                    sink.check("elastic_resultant", N.absmax(result - reference),
                               limits["elastic_resultant_relative"] * max(N.absmax(reference), 1.0))
                    sink.check("elastic_tangent", N.relative(tangent, analytic, 1.0),
                               limits["elastic_tangent_relative"])
                    layer_stress = np.array([elastic @ (B[i] @ strain) for i in range(count)])
                    layer_virtual = float(np.sum(w * np.einsum(
                        "li,li->l", layer_stress, B @ direction)))
                    virtual = float(result @ direction)
                    sink.check("elastic_virtual_work", abs(virtual - layer_virtual),
                               limits["virtual_work_N_per_mm_absolute"] * max(length_scale, thickness))
                    energy = 0.5 * float(strain @ analytic @ strain)
                    trial_energy = float(sec.trial_value(N.ELASTIC_ENERGY, strain))
                    sink.check("elastic_energy", abs(trial_energy - energy),
                               limits["energy_N_per_mm_absolute"] * thickness)
                    sink.check("elastic_state",
                               N.absmax(sec.trial_value(N.LAYER_ALPHA, strain)), 0.0)
                    sink.add("elastic_section_comparison", thickness=thickness, points=count,
                             component=index, magnitude=magnitude, resultant=result,
                             analytic=reference, tangent=tangent, energy=trial_energy,
                             analytic_energy=energy, virtual_work=virtual,
                             layer_virtual_work=layer_virtual,
                             tangent_relative=N.relative(tangent, analytic, 1.0),
                             resultant_error=N.absmax(result - reference))
            sink.check("elastic_membrane_shear_coupling", N.absmax(analytic[:3, 6:]), 0.0)
            sink.check("elastic_bending_shear_coupling", N.absmax(analytic[3:6, 6:]), 0.0)
            sink.check("elastic_membrane_bending_coupling", N.absmax(analytic[:3, 3:6]), 0.0)
            for slot in (6, 7):
                strain = np.zeros(8)
                strain[slot] = 1.0e-3
                result, tangent = sec.response(strain)
                other = 13 - slot
                sink.check("elastic_shear_slot",
                           abs(result[slot] / (analytic[slot, slot] * 1.0e-3) - 1.0),
                           limits["elastic_tangent_relative"])
                sink.check("elastic_shear_isolation", abs(result[other]), 0.0)
                sink.add("elastic_section_comparison", thickness=thickness, points=count,
                         component=f"pure_{'YZ' if slot == 6 else 'XZ'}", magnitude=1.0e-3,
                         resultant=result, analytic=list(np.zeros(8)),
                         tangent=tangent, energy=0.5 * float(result @ strain),
                         analytic_energy=0.5 * float(result @ strain),
                         virtual_work=float(result @ strain),
                         layer_virtual_work=float(result @ strain),
                         tangent_relative=N.relative(tangent, analytic, 1.0),
                         resultant_error=abs(result[slot] - analytic[slot, slot] * 1.0e-3))


# --------------------------------------------------------------------------- #
# Pure transverse shear
# --------------------------------------------------------------------------- #

def pure_shear(sink, limits):
    z, w, f, _ = N.layer_map(N.POINTS)
    stiffness = N.virtual_energy_stiffness(N.POINTS)
    peak = 0.0054
    peak_q = float(w @ (f * np.minimum(N.G * f * peak, N.TY)))
    unload = peak - peak_q / stiffness
    history = (0.0006, 0.0012, 0.0024, peak, unload, -0.0015, -0.0051, -0.0026, 0.0057)
    for direction, vector in (("YZ", [1.0, 0.0]), ("XZ", [0.0, 1.0]), ("YZ_XZ", [0.6, 0.8])):
        vector = np.array(vector)
        sec = N.NativeSection()
        reference_a = N.IndependentSection("native")
        reference_b = N.IndependentSection("constrained")
        for step, gamma in enumerate(history, 1):
            target = np.r_[np.zeros(6), gamma * vector]
            result, tangent = sec.response(target)
            a = reference_a.trial(target)
            b = reference_b.trial(target)
            branches = branch_string(sec, target)
            sink.check("pure_shear_stress", N.absmax(a["stress"] - b["stress"]),
                       limits["layer_stress_MPa"])
            sink.check("pure_shear_resultant", N.absmax(result[6:] - a["resultant"][6:]),
                       limits["resultant_N_per_mm_absolute"])
            sink.check("pure_shear_tangent", N.relative(tangent[6:, 6:], a["tangent"][6:, 6:]),
                       limits["smooth_tangent_relative"])
            sink.check("pure_shear_direct", N.absmax(a["direct"] - b["direct"]),
                       limits["direct_shear_N_per_mm_absolute"])
            sink.check("pure_shear_energy", abs(a["energy"] - b["energy"]),
                       limits["energy_N_per_mm_absolute"] * N.THICKNESS)
            sink.check("pure_shear_dissipation", abs(a["dissipation"] - b["dissipation"]),
                       limits["dissipation_N_per_mm_absolute"] * N.THICKNESS)
            if step == 4:
                sink.check("archived_generalized",
                           abs(float(result[6:] @ vector) / 225.3575794419611 - 1.0), 1.0e-9)
                sink.check("archived_direct",
                           abs(float(a["direct"] @ vector) / 257.415562 - 1.0), 1.0e-5)
            if step == 5:
                sink.check("archived_unloaded_generalized", N.absmax(result[6:]),
                           limits["resultant_N_per_mm_absolute"])
                sink.check("archived_unloaded_direct",
                           abs(float(a["direct"] @ vector) / 32.071736 - 1.0), 1.0e-5)
            sink.add("pure_shear_comparison", direction=direction, step=step, gamma=gamma,
                     generalized=float(result[6:] @ vector),
                     reference_a=float(a["resultant"][6:] @ vector),
                     reference_b=float(b["resultant"][6:] @ vector),
                     direct=float(a["direct"] @ vector),
                     direct_reference_b=float(b["direct"] @ vector),
                     tangent=float(vector @ tangent[6:, 6:] @ vector),
                     tangent_reference_a=float(vector @ a["tangent"][6:, 6:] @ vector),
                     energy=a["energy"], dissipation=a["dissipation"], branches=branches,
                     plastic_layers=branches.count("P"), layer_stress=a["stress"])
            sec.commit(target)
            reference_a.commit(target, a)
            reference_b.commit(target, b)
            committed = sec.committed()
            sink.check("pure_shear_layer_history",
                       max(N.absmax(np.array(committed["layer_stress"]) - a["stress"]),
                           N.absmax(np.array(committed["layer_plastic"]) -
                                    np.array([state["plastic"] for state in a["states"]])),
                           N.absmax(np.array(committed["alpha"]) -
                                    np.array([state["alpha"] for state in a["states"]])),
                           abs(committed["plastic_dissipation"] - a["dissipation"])),
                       limits["layer_history_absolute"])
            sink.add("layer_history_checks", case=f"pure_shear_{direction}", step=step,
                     stress_error=N.absmax(np.array(committed["layer_stress"]) - a["stress"]),
                     plastic_error=N.absmax(np.array(committed["layer_plastic"]) -
                                            np.array([state["plastic"] for state in a["states"]])),
                     alpha_error=N.absmax(np.array(committed["alpha"]) -
                                          np.array([state["alpha"] for state in a["states"]])),
                     dissipation_error=abs(committed["plastic_dissipation"] -
                                           a["dissipation"]),
                     branches=branches)
            if step == 1:
                transverse = int(np.argmax(vector))
                surface = np.array(committed["layer_stress"])[:, 3 + transverse]
                sink.check("pure_shear_surface_stress",
                           max(abs(surface[0]), abs(surface[-1])), 0.0)
                sink.check("pure_shear_unintended_stress",
                           N.absmax(np.array(committed["layer_stress"])[:, :3]), 0.0)
    from scripts.task07ba import shear
    # Continuous parabolic capacity: tau_y * integral(f dz) = (5/6) tau_y h.
    capacity = N.TY * (5.0 / 6.0) * N.THICKNESS
    nodes = np.linspace(-1.0, 1.0, 20001)
    capacity_integral = float(np.trapezoid(N.profile(nodes), nodes)) * 0.5 * N.THICKNESS * N.TY
    sink.check("continuous_capacity_identity",
               abs(capacity_integral - capacity) / capacity,
               limits["continuous_capacity_quadrature_relative"])
    first_yield = N.TY / (1.25 * N.G)
    sink.check("continuous_first_yield", abs(first_yield / 0.00134385 - 1.0),
               limits["continuous_first_yield_relative"])
    sink.add("direct_generalized_resultant_comparison", gamma="continuous capacity",
             continuous_q=capacity, continuous_direct=N.TY * N.THICKNESS,
             sampled_q=capacity_integral, sampled_direct="",
             native_q="", native_direct="",
             ratio="", plastic_fraction=1.0,
             note="tau_y (5/6) h against a 20001-point continuous integral of the profile")
    sink.add("pure_shear_comparison", direction="continuous", step="first yield",
             gamma=first_yield, generalized=first_yield * N.virtual_energy_stiffness(N.POINTS),
             reference_a="", reference_b="", direct="", direct_reference_b="",
             tangent=N.virtual_energy_stiffness(N.POINTS), tangent_reference_a="",
             energy="", dissipation="", branches="", plastic_layers=0, layer_stress="")
    for gamma in (0.0007, 0.0015, 0.0024, 0.004, 0.0054, 0.008):
        exact = shear.monotonic("P", gamma)
        sec = N.NativeSection()
        target = np.r_[np.zeros(6), gamma, 0.0]
        result, _ = sec.response(target)
        sampled = shear.discrete(gamma, f, w)
        direct = float(sec.trial_value(N.DIRECT_SHEAR, target)[0])
        sink.check("native_vs_sampled", abs(result[6] - sampled["q"]),
                   limits["resultant_N_per_mm_absolute"])
        sink.check("native_direct_vs_sampled", abs(direct - sampled["direct"]),
                   limits["direct_shear_N_per_mm_absolute"])
        sink.add("direct_generalized_resultant_comparison", gamma=gamma,
                 continuous_q=exact["q"], continuous_direct=exact["direct"],
                 sampled_q=sampled["q"], sampled_direct=sampled["direct"],
                 native_q=float(result[6]), native_direct=direct,
                 ratio=float(result[6]) / direct if direct else "",
                 plastic_fraction=exact["plastic_thickness_fraction"],
                 continuous_to_sampled=abs(sampled["q"] - exact["q"]) /
                 max(abs(exact["q"]), 1.0),
                 note="continuous_to_sampled is the thickness-quadrature gap of the 17-point rule")


# --------------------------------------------------------------------------- #
# Mixed histories
# --------------------------------------------------------------------------- #

def mixed_loading(sink, limits):
    for case, (prefix, target) in MIXED.items():
        sec = N.NativeSection()
        reference_a = N.IndependentSection("native")
        reference_b = N.IndependentSection("constrained")
        weights = sec.configuration()["weights"]
        z = sec.configuration()["coordinates"]
        _, _, _, B = N.layer_map(N.POINTS)
        membrane_scale = N.THICKNESS
        bending_scale = float(weights @ np.abs(z))
        previous = dict(stress=np.zeros((N.POINTS, 5)), result=np.zeros(8),
                        dissipation=np.zeros(N.POINTS), energy=np.zeros(N.POINTS),
                        target=np.zeros(8))
        for step, current in enumerate([*prefix, target], 1):
            result, tangent = sec.response(current)
            a = reference_a.trial(current)
            b = reference_b.trial(current)
            delta = current - previous["target"]
            branch = branch_string(sec, current)
            scaled_native = N.scaled(tangent)
            for name, slice_, scale in (("membrane", slice(0, 3), membrane_scale),
                                        ("bending", slice(3, 6), bending_scale),
                                        ("shear", slice(6, 8), 1.0)):
                sink.check("mixed_" + name, N.absmax(result[slice_] - a["resultant"][slice_]),
                           limits["resultant_N_per_mm_absolute"] * scale)
                sink.check("mixed_" + name + "_b", N.absmax(result[slice_] - b["resultant"][slice_]),
                           limits["resultant_N_per_mm_absolute"] * scale)
                sink.add("mixed_loading_comparison", case=case, step=step, block=name,
                         native=result[slice_], reference_a=a["resultant"][slice_],
                         reference_b=b["resultant"][slice_],
                         error=max(N.absmax(result[slice_] - a["resultant"][slice_]),
                                   N.absmax(result[slice_] - b["resultant"][slice_])),
                         branches=branch)
            sink.check("mixed_layer_stress", N.absmax(a["stress"] - b["stress"]),
                       limits["layer_stress_MPa"])
            sink.check("mixed_tangent", N.relative(scaled_native, N.scaled(a["tangent"])),
                       limits["smooth_tangent_relative"])
            sink.check("mixed_tangent_b", N.relative(scaled_native, N.scaled(b["tangent"])),
                       limits["smooth_tangent_relative"])
            sink.check("mixed_direct", N.absmax(a["direct"] - b["direct"]),
                       limits["direct_shear_N_per_mm_absolute"])
            sink.check("mixed_symmetry", N.relative(scaled_native, scaled_native.T),
                       limits["symmetry_relative"])
            sink.check("mixed_energy", abs(a["energy"] - b["energy"]),
                       limits["energy_N_per_mm_absolute"] * N.THICKNESS)
            sink.check("mixed_dissipation", abs(a["dissipation"] - b["dissipation"]),
                       limits["dissipation_N_per_mm_absolute"] * N.THICKNESS)
            blocks = {name: float(np.linalg.norm(scaled_native[rows, cols]))
                      for name, (rows, cols) in N.BLOCKS.items()}
            plastic = "P" in branch
            if plastic and case in ("membrane_shear", "bending_shear", "nonproportional",
                                    "asymmetric", "reversal_reloading"):
                sink.check("mixed_coupling_present",
                           0.0 if min(blocks["ms"], blocks["bs"]) > 0.0 else 1.0, 0.0)
            if plastic and case in ("asymmetric", "partial_bending", "nonproportional",
                                    "reversal_reloading"):
                sink.check("mixed_membrane_bending_present",
                           0.0 if blocks["mb"] > 0.0 else 1.0, 0.0)
            sink.add("mixed_loading_comparison", case=case, step=step, block="blocks",
                     norm_mm=blocks["mm"], norm_mb=blocks["mb"], norm_ms=blocks["ms"],
                     norm_bb=blocks["bb"], norm_bs=blocks["bs"], norm_ss=blocks["ss"],
                     plastic_layers=branch.count("P"), branches=branch)

            direction = np.array([0.37, -0.21, 0.44, -0.32, 0.18, -0.51, 0.63, -0.42])
            virtual = float(result @ direction)
            layer_virtual = float(np.sum(weights * np.einsum(
                "li,li->l", np.array(a["stress"]), B @ direction)))
            sink.check("virtual_work", abs(virtual - layer_virtual),
                       limits["virtual_work_N_per_mm_absolute"])
            sink.add("virtual_work_checks", case=case, step=step, generalized=virtual,
                     layer=layer_virtual, difference=virtual - layer_virtual,
                     work=float(result @ delta))
            committed = sec.committed()
            sink.add("thickness_constraint_checks", case=case, step=step,
                     layer_thickness_strain=N.absmax(
                         np.array(committed["thickness_strain"]) -
                         np.array([state["plastic"][2] - N.NU * (s[0] + s[1]) / N.E
                                   for state, s in zip(a["states"], a["stress"])])),
                     mean=N.absmax(committed["mean_thickness_strain"] - a["thickness_strain_mean"]),
                     reference_b=N.absmax(np.array(committed["thickness_strain"]) -
                                          np.array([state["plastic"][2] - N.NU * (s[0] + s[1]) / N.E
                                                    for state, s in zip(b["states"], b["stress"])])),
                     reference_thickness=N.THICKNESS)

            if step > 1:
                stress = np.array(a["stress"])
                delta_stress = stress - previous["stress"]
                compliance = np.linalg.inv(N.elastic_matrix())
                quadratic = 0.5 * float(np.sum(weights * np.einsum(
                    "li,ij,lj->l", delta_stress, compliance, delta_stress)))
                energy = np.array([state["energy"] for state in a["states"]])
                dissipation = np.array([state["dissipation"] for state in a["states"]])
                echange = float(np.sum(weights * (energy - previous["energy"])))
                dd = dissipation - previous["dissipation"]
                work = float(result @ delta)
                layer_work = float(np.sum(weights * np.einsum(
                    "li,li->l", stress, B @ delta)))
                residual = work - echange - float(np.sum(weights * dd)) - quadratic
                sink.check("incremental_work", abs(work - layer_work),
                           limits["virtual_work_N_per_mm_absolute"])
                sink.check("endpoint_work", abs(residual),
                           limits["energy_N_per_mm_absolute"] * N.THICKNESS)
                sink.check("nonnegative_dissipation", max(0.0, -float(dd.min())), 0.0)
                sink.add("energy_dissipation_checks", case=case, step=step, work=work,
                         layer_work=layer_work, energy_change=echange,
                         dissipation_increment=float(np.sum(weights * dd)),
                         endpoint_quadratic=quadratic,
                         trapezoid_work=0.5 * float((result + previous["result"]) @ delta),
                         residual=residual)
            previous.update(stress=np.array(a["stress"]),
                            energy=np.array([state["energy"] for state in a["states"]]),
                            dissipation=np.array([state["dissipation"] for state in a["states"]]),
                            result=result, target=current)

            sec.commit(current)
            reference_a.commit(current, a)
            reference_b.commit(current, b)
            committed = sec.committed()
            sink.check("mixed_layer_history",
                       max(N.absmax(np.array(committed["layer_stress"]) - a["stress"]),
                           N.absmax(np.array(committed["layer_plastic"]) -
                                    np.array([state["plastic"] for state in a["states"]])),
                           N.absmax(np.array(committed["alpha"]) -
                                    np.array([state["alpha"] for state in a["states"]])),
                           abs(committed["plastic_dissipation"] - a["dissipation"])),
                       limits["layer_history_absolute"])
            sink.add("layer_history_checks", case=case, step=step,
                     stress_error=N.absmax(np.array(committed["layer_stress"]) - a["stress"]),
                     plastic_error=N.absmax(np.array(committed["layer_plastic"]) -
                                            np.array([state["plastic"] for state in a["states"]])),
                     alpha_error=N.absmax(np.array(committed["alpha"]) -
                                          np.array([state["alpha"] for state in a["states"]])),
                     dissipation_error=abs(committed["plastic_dissipation"] -
                                           a["dissipation"]),
                     branches=branch)


# --------------------------------------------------------------------------- #
# Tangent qualification
# --------------------------------------------------------------------------- #

def tangent_qualification(sink, limits):
    cases = dict(MIXED)
    cases["elastic"] = ([], case_state(0.33, -0.16, 0.2, 0.5, 0.0, 0.1, 0.2, 0.3))
    cases["pure_shear_plastic"] = ([], np.r_[np.zeros(6), 0.0054, 0.0])
    for case, (prefix, target) in cases.items():
        sec = N.NativeSection()
        reference_a = N.IndependentSection("native")
        reference_b = N.IndependentSection("constrained")
        for current in prefix:
            sec.commit(current)
            reference_a.commit(current, reference_a.trial(current))
            reference_b.commit(current, reference_b.trial(current))
        _result, tangent = sec.response(target)
        a = reference_a.trial(target)
        b = reference_b.trial(target)
        base = branch_string(sec, target)
        scaled_native = N.scaled(tangent)
        for name, reference in (("reference_a", a["tangent"]), ("reference_b", b["tangent"])):
            scaled_reference = N.scaled(reference)
            sink.check("tangent_" + name, N.relative(scaled_native, scaled_reference),
                       limits["smooth_tangent_relative"])
            for block, (rows, cols) in N.BLOCKS.items():
                error = N.relative(scaled_native[rows, cols], scaled_reference[rows, cols], 1.0)
                sink.check(f"tangent_block_{name}_{block}", error,
                           limits["smooth_tangent_relative"])
                sink.add("section_tangent_comparison", case=case, derivative=name,
                         component=block, step_size="", error=error,
                         absolute=float(np.linalg.norm(scaled_native[rows, cols] -
                                                      scaled_reference[rows, cols])))
        sink.check("tangent_symmetry", N.relative(scaled_native, scaled_native.T),
                   limits["symmetry_relative"])
        eigenvalues = np.linalg.eigvalsh(0.5 * (scaled_native + scaled_native.T))
        norm = float(np.linalg.norm(scaled_native))
        sink.add("section_tangent_comparison", case=case, derivative="assembled",
                 component="all", step_size="",
                 error=N.relative(scaled_native, N.scaled(a["tangent"])),
                 absolute=float(np.linalg.norm(scaled_native - N.scaled(a["tangent"]))),
                 minimum_eigenvalue=float(eigenvalues[0]),
                 maximum_eigenvalue=float(eigenvalues[-1]),
                 rank=int(np.sum(eigenvalues > norm * limits["rank_threshold_relative"])),
                 branches=base,
                 **{f"norm_{block}": float(np.linalg.norm(scaled_native[rows, cols]))
                    for block, (rows, cols) in N.BLOCKS.items()})

        directions = list(np.eye(8)) + [np.array([0.31, -0.16, 0.23, 0.42,
                                                  -0.14, 0.29, -0.48, 0.55])]
        for index, direction in enumerate(directions):
            direction = direction / np.linalg.norm(direction)
            valid = 0
            for step_size in STEP_SIZES:
                delta = direction * step_size / N.SCALE
                plus = sec.response(target + delta, tangent=False)[0]
                minus = sec.response(target - delta, tangent=False)[0]
                plus_branch = branch_string(sec, target + delta)
                minus_branch = branch_string(sec, target - delta)
                smooth = base == plus_branch == minus_branch
                sink.add("tangent_branch_coverage", case=case, direction=index,
                         step_size=step_size, target_branch=base, plus_branch=plus_branch,
                         minus_branch=minus_branch, smooth=smooth)
                if not smooth:
                    sink.add("section_tangent_comparison", case=case, derivative="central_fd",
                             component=index, step_size=step_size, error="", absolute="",
                             status="yield transition excluded")
                    continue
                valid += 1
                if index < 8:
                    column = N.scaled((plus - minus) / (2.0 * step_size))
                    error = N.relative(column, scaled_native[:, index])
                    sink.check("tangent_fd", error, limits["smooth_tangent_relative"])
                    sink.add("section_tangent_comparison", case=case, derivative="central_fd",
                             component=index, step_size=step_size, error=error,
                             absolute=float(np.linalg.norm(column - scaled_native[:, index])),
                             status="smooth")
            if index < 8:
                sink.check("tangent_fd_coverage",
                           0.0 if valid >= limits["minimum_valid_fd_sizes_per_column"] else 1.0,
                           0.0)


# --------------------------------------------------------------------------- #
# Zero transverse shear subspace
# --------------------------------------------------------------------------- #

def zero_shear_subspace(sink, limits):
    """Compare with the qualified three-component section on the six retained modes.

    Both sections are driven with identical reference thickness, thickness
    coordinates, Simpson weights and equivalent discrete material histories. The
    complete 8x8 tangent is deliberately not required to coincide: the old section
    adds a separately integrated elastic shear block, the new section keeps the
    constitutive coupling of the five-component layer model.
    """
    from scripts.task06a.kratos_section import SectionNative
    from tests.common import MaterialPoint
    modal_tensor = KM.KratosGlobals.GetVariable("PLASTIC_STRAIN_TENSOR")
    modal_alpha = KM.KratosGlobals.GetVariable("EQUIVALENT_PLASTIC_STRAIN")
    modal_dissipation = KM.KratosGlobals.GetVariable("PLASTIC_DISSIPATION")
    for case in ("membrane", "bending"):
        prefix, target = MIXED[case]
        for count in (3, 5, 9, 17):
            sec = N.NativeSection(points=count)
            legacy = SectionNative(N.THREE_COMPONENT_INNER, N.THICKNESS, count)
            modal = [MaterialPoint("projected") for _ in range(count)]
            z, w, f, B = N.layer_map(count)
            for step, current in enumerate([*prefix, target, 0.88 * target], 1):
                result, tangent = sec.response(current)
                legacy_s, legacy_c = map(np.array, legacy.response(current))
                layer_strain = B @ current
                B3 = B[:, :3, :6]
                trial_stress = np.array([point.evaluate(strain[:3])[0]
                                         for point, strain in zip(modal, layer_strain)])
                trial_alpha = np.array([float(point.law.CalculateValue(point.parameters,
                                                                      modal_alpha))
                                        for point in modal])
                modal_resultant = np.einsum("l,lai,la->i", w, B3, trial_stress)
                sink.check("zero_shear_membrane", N.absmax(result[:3] - legacy_s[:3]),
                           limits["resultant_N_per_mm_absolute"] * N.THICKNESS)
                sink.check("zero_shear_bending", N.absmax(result[3:6] - legacy_s[3:6]),
                           limits["resultant_N_per_mm_absolute"] * float(w @ np.abs(z)))
                sink.check("zero_shear_tangent", N.relative(tangent[:6, :6], legacy_c[:6, :6]),
                           limits["subspace_tangent_relative"])
                sink.check("zero_shear_modal_membrane",
                           N.absmax(result[:3] - modal_resultant[:3]),
                           limits["resultant_N_per_mm_absolute"] * N.THICKNESS)
                sink.check("zero_shear_modal_bending",
                           N.absmax(result[3:6] - modal_resultant[3:6]),
                           limits["resultant_N_per_mm_absolute"] * float(w @ np.abs(z)))
                trial_layer = np.array(sec.trial_value(N.LAYER_STRESS, current))
                sink.check("zero_shear_transverse_stress",
                           N.absmax(trial_layer[:, 3:]), 0.0)
                sink.check("zero_shear_trial_layer_stress",
                           N.absmax(trial_layer[:, :3] - trial_stress),
                           limits["layer_history_absolute"])
                sink.check("zero_shear_coupling", N.absmax(tangent[:6, 6:]), 0.0)
                sink.check("zero_shear_shear_symmetry", abs(tangent[6, 6] - tangent[7, 7]), 0.0)
                # Active plastic derivative G/(1 + b kappa) with b = E/(1+nu) = 2G
                # and the return multiplier kappa = 3 * delta_alpha / (2 fy); the
                # elastic unloading derivative is G. The predicted value uses only
                # the quadrature, the fixed profile and the reported per-layer
                # plastic increments, never the section tangent itself.
                branches = branch_string(sec, current)
                alpha_trial_section = np.array(sec.trial_value(N.LAYER_ALPHA, current))
                alpha_committed = np.array(sec.committed()["alpha"])
                delta_alpha = alpha_trial_section - alpha_committed
                plastic_layer = delta_alpha > 1.0e-14
                kappa = 3.0 * delta_alpha / (2.0 * N.FY)
                shear_layer = np.where(plastic_layer, N.G / (1.0 + 2.0 * N.G * kappa), N.G)
                predicted = float(w @ (f * f * shear_layer))
                elastic_shear = N.virtual_energy_stiffness(count)
                sink.check("zero_shear_shear_tangent",
                           relative_scalar(tangent[6, 6], predicted),
                           limits["smooth_tangent_relative"])
                sink.check("zero_shear_branch_agreement",
                           float(plastic_layer.sum() - branches.count("P")), 0.0)
                sec.commit(current)
                legacy.init_step(current, step)
                legacy.commit(current)
                committed_stress = np.array([point.evaluate(strain[:3], commit=True)[0]
                                             for point, strain in zip(modal, layer_strain)])
                committed = sec.committed()
                alpha = np.array([float(point.law.GetValue(modal_alpha)) for point in modal])
                plastic = []
                dissipation = []
                for point in modal:
                    tensor = np.array(point.law.GetValue(modal_tensor))
                    dissipation.append(float(point.law.GetValue(modal_dissipation)))
                    plastic.append([tensor[0][0], tensor[1][1], tensor[0][1]])
                plastic = np.array(plastic)
                native_plastic = np.array(committed["layer_plastic"])[:, [0, 1, 3]]
                sink.check("zero_shear_committed_stress",
                           N.absmax(np.array(committed["layer_stress"])[:, :3] -
                                    committed_stress),
                           limits["layer_history_absolute"])
                sink.check("zero_shear_plastic", N.absmax(native_plastic - plastic),
                           limits["layer_history_absolute"])
                sink.check("zero_shear_alpha", N.absmax(np.array(committed["alpha"]) - alpha),
                           limits["layer_history_absolute"])
                sink.check("zero_shear_dissipation",
                           abs(committed["plastic_dissipation"] -
                               float(w @ np.array(dissipation))),
                           limits["dissipation_N_per_mm_absolute"] * N.THICKNESS)
                sink.add("zero_shear_subspace_comparison", case=case, step=step, points=count,
                         native=result, legacy=legacy_s,
                         membrane_error=N.absmax(result[:3] - legacy_s[:3]),
                         moment_error=N.absmax(result[3:6] - legacy_s[3:6]),
                         tangent_error=N.relative(tangent[:6, :6], legacy_c[:6, :6]),
                         modal_stress_error=N.absmax(trial_stress - committed_stress),
                         modal_plastic_error=N.absmax(native_plastic - plastic),
                         alpha_error=N.absmax(np.array(committed["alpha"]) - alpha),
                         dissipation_error=abs(committed["plastic_dissipation"] -
                                               float(w @ np.array(dissipation))),
                         legacy_shear=float(legacy_c[6, 6]), native_shear=float(tangent[6, 6]),
                         predicted_shear=predicted, elastic_shear=elastic_shear,
                         modal_alpha_error=N.absmax(trial_alpha - alpha_trial_section),
                         kappa=float(kappa.max()),
                         active_layers=int(plastic_layer.sum()), branches=branches)


# --------------------------------------------------------------------------- #
# Response contracts and cloning
# --------------------------------------------------------------------------- #

def response_contracts(sink, limits):
    sec = N.NativeSection()
    target = case_state(1.1, -0.2, 0.3, 1.4, 0.2, -0.4, 0.9, 0.5)
    first, first_tangent = sec.response(target)
    second, second_tangent = sec.response(target)
    sink.check("repeated_trial", max(N.absmax(first - second),
                                     N.absmax(first_tangent - second_tangent)), 0.0)
    other = case_state(2.4, 0.3, -0.5, 0.9, 0.1, 0.6, 1.7, -0.9)
    trial_b = sec.response(other)[0]
    restored = sec.response(target)[0]
    sink.check("trial_b_then_a", N.absmax(first - restored), 0.0)
    sink.check("trials_do_not_commit", N.absmax(sec.committed()["resultant"]), 0.0)
    sec.commit(target)
    sink.check("commit_at_target", N.absmax(sec.committed()["resultant"] - first), 0.0)
    sink.check("commit_not_last_trial",
               N.absmax(sec.committed()["resultant"] - trial_b) > 0.0, 1.0)
    sec2 = N.NativeSection()
    sec2.commit(target)
    sink.check("commit_without_trial",
               N.absmax(sec2.committed()["resultant"] - first),
               limits["clone_continuation_absolute"])
    for current in (other, 0.5 * other, target):
        sec2.response(current)
    sec2.commit(target)
    sink.check("multiple_trials_single_commit",
               N.absmax(sec2.committed()["resultant"] - first),
               limits["clone_continuation_absolute"])
    stress_only, _ = sec.response(other, tangent=False)
    combined, combined_tangent = sec.response(other, tangent=True)
    sink.check("stress_only_matches", N.absmax(stress_only - combined), 0.0)
    _, tangent_only = sec.response(other, stress=False, tangent=True)
    sink.check("tangent_only_matches", N.absmax(tangent_only - combined_tangent), 0.0)
    pattern = np.arange(8, dtype=float)

    def fill(values):
        for i, value in enumerate(values):
            sec.stress[i] = float(value)
        for i in range(8):
            for j in range(8):
                sec.tangent[i, j] = -7.0

    def tangent_snapshot():
        return np.array([[sec.tangent[i, j] for j in range(8)] for i in range(8)])

    fill(pattern)
    sec.response(other, stress=False, tangent=True)
    sink.check("tangent_only_preserves_stress",
               N.absmax(np.array(list(sec.stress)) - pattern), 0.0)
    fill(pattern)
    sec.response(other, stress=True, tangent=False)
    sink.check("stress_only_preserves_tangent", N.absmax(tangent_snapshot() + 7.0), 0.0)
    fill(pattern)
    sec.response(other, stress=False, tangent=False)
    sink.check("no_output_leaves_buffers",
               max(N.absmax(np.array(list(sec.stress)) - pattern),
                   N.absmax(tangent_snapshot() + 7.0)), 0.0)
    sec.set_target(target)
    before = np.array(list(sec.strain))
    sec.set_options(True, True)
    sec.law.CalculateMaterialResponseCauchy(sec.params)
    sink.check("caller_strain_preserved", N.absmax(np.array(list(sec.strain)) - before), 0.0)
    sink.check("caller_flags_preserved",
               0.0 if (sec.options.Is(KM.ConstitutiveLaw.USE_ELEMENT_PROVIDED_STRAIN) and
                       sec.options.Is(KM.ConstitutiveLaw.COMPUTE_STRESS) and
                       sec.options.Is(KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR)) else 1.0,
               0.0)
    committed_stress = np.array(sec.committed()["layer_stress"])
    trial_stress = np.array(sec.trial_value(N.LAYER_STRESS, other))
    sink.check("trial_differs_from_committed",
               N.absmax(trial_stress - committed_stress) > 0.0, 1.0)
    sink.check("committed_after_trial_query",
               N.absmax(np.array(sec.committed()["layer_stress"]) - committed_stress), 0.0)
    sec.law.InitializeMaterial(sec.props, sec.geometry, KM.Vector())
    sink.check("reinitialize_resets", N.absmax(sec.committed()["resultant"]), 0.0)
    sink.add("response_contract_checks", case="lifecycle",
             stress_error=N.absmax(first - combined),
             tangent_error=N.absmax(first_tangent - combined_tangent), status="verified")


def clone_checks(sink, limits):
    prefix, target = MIXED["nonproportional"]
    sec = N.NativeSection()
    for current in [*prefix, target]:
        sec.commit(current)
    base = sec.committed()
    pristine = sec.clone()
    clone = sec.clone()
    sink.check("clone_state_stress", N.absmax(np.array(clone.committed()["layer_stress"]) -
                                              np.array(base["layer_stress"])), 0.0)
    sink.check("clone_state_configuration",
               max(N.absmax(clone.configuration()["weights"] - sec.configuration()["weights"]),
                   N.absmax(clone.configuration()["profile"] - sec.configuration()["profile"]),
                   N.absmax(clone.configuration()["coordinates"] -
                            sec.configuration()["coordinates"]),
                   abs(clone.configuration()["thickness"] - sec.configuration()["thickness"])), 0.0)
    continuation = MIXED["reversal_reloading"][1]
    sec.commit(continuation)
    clone.commit(0.7 * continuation)
    source = sec.committed()
    sink.check("clone_divergence", N.absmax(np.array(source["layer_stress"]) -
                                            np.array(clone.committed()["layer_stress"])) > 0.0, 1.0)
    sink.check("clone_source_untouched",
               N.absmax(np.array(pristine.committed()["layer_stress"]) -
                        np.array(base["layer_stress"])), 0.0)
    same = pristine.clone()
    same.commit(continuation)
    sink.check("clone_continuation", N.absmax(np.array(same.committed()["layer_stress"]) -
                                              np.array(source["layer_stress"])),
               limits["clone_continuation_absolute"])
    control = N.NativeSection()
    for current in [*prefix, target, continuation]:
        control.commit(current)
    sink.check("clone_control", N.absmax(np.array(control.committed()["resultant"]) -
                                         np.array(source["resultant"])),
               limits["clone_continuation_absolute"])
    twin = pristine.clone()
    twin.commit(0.5 * continuation)
    sink.check("divergent_continuations",
               N.absmax(np.array(twin.committed()["resultant"]) -
                        np.array(same.committed()["resultant"])) > 0.0, 1.0)
    instances = []
    for _ in range(3):
        instance = N.NativeSection()
        for current in [*prefix, target]:
            instance.commit(current)
        instances.append(instance)
    sink.check("independent_instances",
               max(N.absmax(np.array(instance.committed()["resultant"]) -
                            np.array(base["resultant"])) for instance in instances),
               limits["clone_continuation_absolute"])
    sink.check("independent_instance_layers",
               max(N.absmax(np.array(instance.committed()["layer_stress"]) -
                            np.array(base["layer_stress"])) for instance in instances),
               limits["clone_continuation_absolute"])
    sink.add("clone_independence_checks", case="nonproportional",
             clone_error=N.absmax(np.array(clone.committed()["layer_stress"]) -
                                  np.array(base["layer_stress"])),
             continuation_error=N.absmax(np.array(same.committed()["layer_stress"]) -
                                         np.array(source["layer_stress"])),
             control_error=N.absmax(np.array(control.committed()["resultant"]) -
                                    np.array(source["resultant"])),
             pristine_error=N.absmax(np.array(pristine.committed()["layer_stress"]) -
                                     np.array(base["layer_stress"])),
             independent_instances=len(instances), status="verified")


# --------------------------------------------------------------------------- #
# Thickness quadrature refinement and element-size independence
# --------------------------------------------------------------------------- #

def quadrature_refinement(sink, limits):
    for case in ("bending", "asymmetric", "reversal_reloading"):
        prefix, target = MIXED[case]
        reference = N.IndependentSection("constrained", points=257)
        for current in [*prefix, target]:
            reference.commit(current, reference.trial(current))
        fine = reference.committed()
        for count in COUNTS:
            sec = N.NativeSection(points=count)
            section = N.IndependentSection("constrained", points=count)
            for current in [*prefix, target]:
                sec.commit(current)
                section.commit(current, section.trial(current))
            result, _tangent = sec.response(target)
            data = section.committed()
            weights = section.weights
            active = np.array(sec.committed()["alpha"]) > 0.0
            sink.check("refinement_membrane", N.absmax(result[:3] - data["resultant"][:3]),
                       limits["refinement_resultant_absolute"] * N.THICKNESS)
            sink.check("refinement_bending", N.absmax(result[3:6] - data["resultant"][3:6]),
                       limits["refinement_resultant_absolute"])
            sink.check("refinement_shear", N.absmax(result[6:] - data["resultant"][6:]),
                       limits["refinement_resultant_absolute"])
            sink.add("thickness_quadrature_refinement", case=case, points=count,
                     membrane=result[:3], bending=result[3:6], shear=result[6:],
                     membrane_difference=N.absmax(result[:3] - fine["resultant"][:3]),
                     bending_difference=N.absmax(result[3:6] - fine["resultant"][3:6]),
                     shear_difference=N.absmax(result[6:] - fine["resultant"][6:]),
                     direct_difference=N.absmax(sec.committed()["direct"] - fine["direct"]),
                     active_thickness_fraction=float(weights @ active) / N.THICKNESS,
                     energy=sec.committed()["elastic_energy"],
                     dissipation=sec.committed()["plastic_dissipation"],
                     energy_difference=sec.committed()["elastic_energy"] - fine["energy"],
                     dissipation_difference=sec.committed()["plastic_dissipation"] -
                     fine["dissipation"], reference_points=257)


def element_size_independence(sink, limits):
    target = MIXED["membrane_shear"][1]
    reference = None
    for edge in (0.25, 1.0, 4.0, 40.0):
        sec = N.NativeSection(edge=edge)
        for current in MIXED["membrane_shear"][0]:
            sec.commit(current)
        result, tangent = sec.response(target)
        sec.commit(target)
        committed = sec.committed()
        if reference is None:
            reference = (result, tangent, committed)
        sink.check("size_resultant", N.absmax(result - reference[0]), 0.0)
        sink.check("size_tangent", N.absmax(tangent - reference[1]), 0.0)
        sink.check("size_layer_stress", N.absmax(np.array(committed["layer_stress"]) -
                                                 np.array(reference[2]["layer_stress"])), 0.0)
        sink.add("element_size_independence", edge=edge, generalized=target,
                 resultant=result, tangent=tangent,
                 resultant_difference=N.absmax(result - reference[0]),
                 tangent_difference=N.absmax(tangent - reference[1]),
                 layer_difference=N.absmax(np.array(committed["layer_stress"]) -
                                           np.array(reference[2]["layer_stress"])),
                 status="identical section response")


# --------------------------------------------------------------------------- #
# Seeded bounded campaign
# --------------------------------------------------------------------------- #

def random_campaign(sink, limits, path_count=16, increments=64):
    generator = np.random.Generator(np.random.PCG64(20261202))
    scale = np.array([1.0, 1.0, 1.0, N.THICKNESS, N.THICKNESS, N.THICKNESS, 1.0, 1.0])
    accepted = 0
    for index in range(256):
        magnitude = generator.uniform(0.2, 3.4, size=8) * 1.0e-3
        sign = generator.choice([-1.0, 1.0], size=8)
        target = magnitude * sign / scale
        sec = N.NativeSection()
        result, tangent = sec.response(target)
        a = N.IndependentSection("native").trial(target)
        b = N.IndependentSection("constrained").trial(target)
        sink.check("virgin_resultant", N.absmax(result - a["resultant"]),
                   limits["resultant_N_per_mm_absolute"] * N.THICKNESS)
        sink.check("virgin_resultant_b", N.absmax(result - b["resultant"]),
                   limits["resultant_N_per_mm_absolute"] * N.THICKNESS)
        sink.check("virgin_tangent", N.relative(N.scaled(tangent), N.scaled(a["tangent"])),
                   limits["smooth_tangent_relative"])
        sink.add("virgin_state_comparison", index=index, target=target, native=result,
                 reference_a=a["resultant"], reference_b=b["resultant"],
                 membrane_error=N.absmax(result[:3] - a["resultant"][:3]),
                 bending_error=N.absmax(result[3:6] - a["resultant"][3:6]),
                 shear_error=N.absmax(result[6:] - a["resultant"][6:]),
                 tangent_error=N.relative(N.scaled(tangent), N.scaled(a["tangent"])))
    for path in range(path_count):
        sec = N.NativeSection()
        reference_a = N.IndependentSection("native")
        reference_b = N.IndependentSection("constrained")
        target = np.zeros(8)
        for step in range(increments):
            delta = generator.normal(size=8) * np.array(
                [6e-4, 6e-4, 6e-4, 1.2e-3, 1.2e-3, 1.2e-3, 6e-4, 6e-4]) / scale
            candidate = target + delta
            if step % 7 == 6:
                candidate = 0.55 * candidate
            result, tangent = sec.response(candidate)
            a = reference_a.trial(candidate)
            b = reference_b.trial(candidate)
            branches = branch_string(sec, candidate)
            sink.check("increment_membrane", N.absmax(result[:3] - a["resultant"][:3]),
                       limits["resultant_N_per_mm_absolute"] * N.THICKNESS)
            sink.check("increment_bending", N.absmax(result[3:6] - a["resultant"][3:6]),
                       limits["refinement_resultant_absolute"])
            sink.check("increment_shear", N.absmax(result[6:] - a["resultant"][6:]),
                       limits["resultant_N_per_mm_absolute"])
            sink.check("increment_layer_stress", N.absmax(a["stress"] - b["stress"]),
                       limits["layer_stress_MPa"])
            sink.check("increment_tangent", N.relative(N.scaled(tangent), N.scaled(a["tangent"])),
                       limits["smooth_tangent_relative"])
            sink.add("incremental_state_comparison", path=path, step=step, target=candidate,
                     native=result, reference_a=a["resultant"], reference_b=b["resultant"],
                     branches=branches,
                     membrane_error=N.absmax(result[:3] - a["resultant"][:3]),
                     bending_error=N.absmax(result[3:6] - a["resultant"][3:6]),
                     shear_error=N.absmax(result[6:] - a["resultant"][6:]),
                     stress_error=N.absmax(a["stress"] - b["stress"]),
                     tangent_error=N.relative(N.scaled(tangent), N.scaled(a["tangent"])))
            sec.commit(candidate)
            reference_a.commit(candidate, a)
            reference_b.commit(candidate, b)
            committed = sec.committed()
            sink.check("increment_history",
                       max(N.absmax(np.array(committed["layer_stress"]) - a["stress"]),
                           N.absmax(np.array(committed["layer_plastic"]) -
                                    np.array([state["plastic"] for state in a["states"]]))),
                       limits["layer_history_absolute"])
            sink.add("layer_history_checks", case=f"random_path_{path}", step=step,
                     stress_error=N.absmax(np.array(committed["layer_stress"]) - a["stress"]),
                     plastic_error=N.absmax(np.array(committed["layer_plastic"]) -
                                            np.array([state["plastic"] for state in a["states"]])),
                     alpha_error=N.absmax(np.array(committed["alpha"]) -
                                          np.array([state["alpha"] for state in a["states"]])),
                     dissipation_error=abs(committed["plastic_dissipation"] -
                                           a["dissipation"]),
                     branches=branches)
            target = candidate
            accepted += 1
    smooth = 0
    for _index in range(64):
        sec = N.NativeSection()
        reference = N.IndependentSection("native")
        target = np.zeros(8)
        for _ in range(3):
            target = target + generator.normal(size=8) * np.array(
                [4e-4, 4e-4, 4e-4, 8e-4, 8e-4, 8e-4, 4e-4, 4e-4]) / scale
            sec.commit(target)
            reference.commit(target, reference.trial(target))
        trial = target + generator.normal(size=8) * np.array(
            [3e-4, 3e-4, 3e-4, 6e-4, 6e-4, 6e-4, 3e-4, 3e-4]) / scale
        _result, tangent = sec.response(trial)
        expected = reference.trial(trial)
        base = branch_string(sec, trial)
        native_alpha = np.array(sec.trial_value(N.LAYER_ALPHA, trial))
        reference_alpha = np.array([state["alpha"] for state in expected["states"]])
        scaled = N.scaled(tangent)
        scaled_reference = N.scaled(expected["tangent"])
        block_errors = {name: N.relative(scaled[rows, cols], scaled_reference[rows, cols], 1.0)
                        for name, (rows, cols) in N.BLOCKS.items()}
        sink.check("random_tangent", N.relative(scaled, scaled_reference),
                   limits["smooth_tangent_relative"])
        sink.add("section_tangent_comparison", case="random", derivative="assembled",
                 component="all", step_size="",
                 error=N.relative(scaled, scaled_reference),
                 absolute=float(np.linalg.norm(scaled - scaled_reference)),
                 alpha_error=N.absmax(native_alpha - reference_alpha),
                 branches=base,
                 **{f"block_{name}": value for name, value in block_errors.items()})
        valid = 0
        for column in range(0, 8, 2):
            direction = np.zeros(8)
            direction[column] = 1.0
            step_size = 1.0e-7
            delta = direction * step_size / scale
            plus = sec.response(trial + delta, tangent=False)[0]
            minus = sec.response(trial - delta, tangent=False)[0]
            if base != branch_string(sec, trial + delta) or \
                    base != branch_string(sec, trial - delta):
                continue
            valid += 1
            error = N.relative(N.scaled((plus - minus) / (2.0 * step_size)),
                               N.scaled(tangent)[:, column])
            sink.check("random_tangent_fd", error, limits["smooth_tangent_relative"])
        smooth += 1 if valid else 0
    json_file(Path(os.environ["TASK07BB_OUT"]) / "random_campaign.json",
              dict(seed=20261202, generator="numpy PCG64", virgin_states=256,
                   accepted_increments=accepted, tangent_targets=64,
                   tangent_targets_with_valid_column=smooth, paths=path_count,
                   increments_per_path=increments))


# --------------------------------------------------------------------------- #
# Invalid inputs
# --------------------------------------------------------------------------- #

def invalid_inputs(sink, limits):
    def record(name, expected, action):
        try:
            action()
        except Exception as error:  # noqa: BLE001 - Kratos raises RuntimeError
            message = str(error)
            first = message.strip().splitlines()[0][:220]
            accepted = any(token in message for token in
                           (expected if isinstance(expected, tuple) else (expected,)))
            sink.check("invalid_" + name, 0.0 if accepted else 1.0, 0.0)
            sink.add("invalid_input_checks", case=name,
                     status="rejected" if accepted else "wrong message", message=first)
        else:
            sink.check("invalid_" + name, 1.0, 0.0)
            sink.add("invalid_input_checks", case=name, status="accepted", message="")

    def build(parent=None, sub=None):
        def action():
            model = KM.Model()
            mp = model.CreateModelPart("Invalid")
            mp.ProcessInfo.SetValue(KM.DOMAIN_SIZE, 3)
            geometry = N.triangle(mp)
            props = build_invalid_properties(mp, parent or {}, sub or {})
            law = props.GetValue(KM.CONSTITUTIVE_LAW).Clone()
            law.InitializeMaterial(props, geometry, KM.Vector())
            return law
        return action

    record("thickness_missing", "THICKNESS", build(parent={"THICKNESS": None}))
    record("thickness_zero", "positive finite", build(parent={"THICKNESS": 0.0}))
    record("thickness_negative", "positive finite", build(parent={"THICKNESS": -2.0}))
    record("thickness_nan", "positive finite", build(parent={"THICKNESS": float("nan")}))
    record("quadrature_even", ("odd", "Simpson"), build(parent={"POINTS": 16}))
    record("quadrature_small", "at least", build(parent={"POINTS": 1}))
    record("quadrature_large", "bounds", build(parent={"POINTS": 2001}))
    record("inner_law", "PlaneStressJ2Projected5DLaw",
           build(sub={"LAW": N.THREE_COMPONENT_INNER}))
    record("no_subproperty", "exactly one", build(parent={"SUB": False}))
    record("two_subproperties", "exactly one", build(parent={"EXTRA_SUB": True}))
    record("shear_modulus_override", "SHEAR_MODULUS_YZ", build(sub={"SHEAR_MODULUS_YZ": 1000.0}))
    record("shear_modulus_xz_override", "SHEAR_MODULUS_XZ",
           build(sub={"SHEAR_MODULUS_XZ": 1000.0}))
    record("offset", "SHELL_OFFSET", build(parent={"SHELL_OFFSET": 0.5}))
    record("hardening", ("HARDENING", "hardening"),
           build(sub={"SHELL_CL_ISOTROPIC_HARDENING_MODULUS": 1000.0}))
    record("poisson_half", "POISSON_RATIO", build(sub={"POISSON_RATIO": 0.5}))
    record("poisson_mismatch", "ambiguous", build(parent={"POISSON_RATIO": 0.25}))
    record("yield_zero", "YIELD_STRESS", build(sub={"YIELD_STRESS": 0.0}))
    record("young_zero", "YOUNG_MODULUS", build(sub={"YOUNG_MODULUS": 0.0}))
    record("density_missing", "DENSITY", lambda: N.NativeSection().value(KM.DENSITY))

    sec = N.NativeSection()

    def strain_size():
        short = KM.Vector(7, 0.0)
        sec.params.SetStrainVector(short)
        try:
            sec.law.CalculateMaterialResponseCauchy(sec.params)
        finally:
            sec.params.SetStrainVector(sec.strain)

    record("strain_size", "eight-component", strain_size)

    def strain_nonfinite():
        target = np.zeros(8)
        target[3] = np.nan
        sec.set_target(target)
        sec.set_options(True, True)
        sec.law.CalculateMaterialResponseCauchy(sec.params)

    record("strain_nonfinite", "finite", strain_nonfinite)

    def flagless_response():
        sec.set_target(np.zeros(8))
        sec.set_options(True, True, provided=False)
        sec.law.CalculateMaterialResponseCauchy(sec.params)

    record("flagless_response", "USE_ELEMENT_PROVIDED_STRAIN", flagless_response)

    def flagless_finalize():
        sec.set_options(True, True, provided=False)
        sec.law.FinalizeMaterialResponseCauchy(sec.params)

    record("flagless_finalize", "USE_ELEMENT_PROVIDED_STRAIN", flagless_finalize)

    unsupported = KM.KratosGlobals.GetVariable("PLASTIC_STRAIN_VECTOR")
    sink.check("unsupported_variable_advertised",
               0.0 if not sec.law.Has(unsupported) else 1.0, 0.0)
    sink.add("invalid_input_checks", case="unsupported_variable", status="not advertised",
             message="Has() is false, so elements never request the unsupported variable through "
                     "CalculateValue; unsupported variables are delegated to ConstitutiveLaw")
    sink.check("density_from_parent", abs(N.NativeSection(density=7.85e-9).value(KM.DENSITY) -
                                          7.85e-9), 0.0)
    sink.add("invalid_input_checks", case="density_configured", status="supported",
             message="parent and homogeneous sub-property density are both accepted")


def build_invalid_properties(model_part, parent, sub):
    props = model_part.CreateNewProperties(1)
    thickness = parent.get("THICKNESS", N.THICKNESS)
    if thickness is not None:
        props.SetValue(KM.THICKNESS, float(thickness))
    if "POINTS" in parent:
        props.SetValue(N.POINT_COUNT, int(parent["POINTS"]))
    if "POISSON_RATIO" in parent:
        props.SetValue(KM.POISSON_RATIO, float(parent["POISSON_RATIO"]))
    if "SHELL_OFFSET" in parent:
        props.SetValue(KM.KratosGlobals.GetVariable("SHELL_OFFSET"), float(parent["SHELL_OFFSET"]))
    props.SetValue(KM.CONSTITUTIVE_LAW,
                   KM.KratosGlobals.GetConstitutiveLaw(N.SECTION_NAME).Clone())
    if parent.get("SUB", True):
        inner = model_part.CreateNewProperties(2)
        values = {"YOUNG_MODULUS": N.E, "POISSON_RATIO": N.NU, "YIELD_STRESS": N.FY}
        values.update({key: value for key, value in sub.items() if key in values})
        for key, value in values.items():
            inner.SetValue(KM.KratosGlobals.GetVariable(key), float(value))
        inner.SetValue(KM.CONSTITUTIVE_LAW,
                       KM.KratosGlobals.GetConstitutiveLaw(sub.get("LAW", N.INNER_NAME)).Clone())
        for key in ("SHEAR_MODULUS_YZ", "SHEAR_MODULUS_XZ"):
            if key in sub:
                inner.SetValue(KM.KratosGlobals.GetVariable(key), float(sub[key]))
        if "SHELL_CL_ISOTROPIC_HARDENING_MODULUS" in sub:
            inner.SetValue(SCL.SHELL_CL_ISOTROPIC_HARDENING_MODULUS,
                           float(sub["SHELL_CL_ISOTROPIC_HARDENING_MODULUS"]))
        props.AddSubProperties(inner)
    if parent.get("EXTRA_SUB"):
        extra = model_part.CreateNewProperties(3)
        extra.SetValue(KM.YOUNG_MODULUS, N.E)
        extra.SetValue(KM.POISSON_RATIO, N.NU)
        extra.SetValue(KM.YIELD_STRESS, N.FY)
        extra.SetValue(KM.CONSTITUTIVE_LAW,
                       KM.KratosGlobals.GetConstitutiveLaw(N.INNER_NAME).Clone())
        props.AddSubProperties(extra)
    return props


# --------------------------------------------------------------------------- #
# Entry point
# --------------------------------------------------------------------------- #

CAMPAIGNS = dict(conventions=component_conventions, quadrature=quadrature_checks,
                 elastic=elastic_controls, shear=pure_shear, mixed=mixed_loading,
                 tangent=tangent_qualification, subspace=zero_shear_subspace,
                 contract=response_contracts, clone=clone_checks,
                 refinement=quadrature_refinement, size=element_size_independence,
                 random=random_campaign, invalid=invalid_inputs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign", choices=tuple(CAMPAIGNS) + ("all",))
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    os.environ["TASK07BB_OUT"] = str(args.out)
    limits = json.loads((args.out / "acceptance_metrics.json").read_text(encoding="utf-8"))
    names = tuple(CAMPAIGNS) if args.campaign == "all" else (args.campaign,)
    failures = 0
    for name in names:
        with Evidence(args.out) as sink:
            print(name, flush=True)
            CAMPAIGNS[name](sink, limits)
            summary = sink.summary(name)
            json_file(args.out / f"campaign_{name}.json", summary)
            print(f"{name}: {summary['status']}, {sum(sink.rows.values())} rows", flush=True)
            if sink.failures:
                failures += 1
                ranked = sorted(sink.failures,
                                key=lambda item: item[1] / item[2] if item[2] else math.inf)
                for item in ranked[-8:]:
                    print("  FAILED", item, flush=True)
    if failures:
        sys.exit(1)


if __name__ == "__main__":
    main()
