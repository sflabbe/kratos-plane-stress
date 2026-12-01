"""Task 03b — native plane-stress J2 constitutive qualification.

Qualifies PlaneStressJ2ProjectedLaw and PlaneStressJ2ElastoPlasticLaw (H=0)
against the independent modal backward-Euler reference (bisection solve of the
plane-stress consistency equation, reused from verification.stock_replay), an
independent constrained 3D radial-return reference, and the stock Kratos
plane-stress J2 law. Verifies the analytical tangent by central finite
differences from isolated committed states, constitutive state management, and
the modern-shell interface surface. N, mm, MPa; engineering shear strain.

Run in the pinned WSL2 environment via scripts/run_projected_qualification.sh.
Writes results/projected_qualification/{stress,tangent,state}_comparison.csv
and metadata.json after the suite passes.
"""
import csv
import hashlib
import json
import math
import platform
import random
import sys
import unittest
from pathlib import Path

import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.ConstitutiveLawsApplication as CLA
import KratosMultiphysics.ShellConstitutiveLawsApplication as SCL

from tests.common import MaterialPoint, E, NU, FY
from verification.stock_replay import (
    modal_backward_euler, elastic as ps_elastic, equivalent as q_of,
    gradient as flow_gradient, flow_diagnostics, strain_history, stock_wheel,
    archived_cases, PATHS, CONTROL_STEPS, REFINED_STEPS,
)

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results" / "projected_qualification"

# Established acceptance targets (docs/VERIFICATION_PLAN.md, Tasks 01-03a).
STRESS_TOL_PROJECTED = 1e-4      # MPa, absolute, projected vs exact discrete BE
STRESS_TOL_CONSTRAINED = 5e-3     # MPa, constrained 3D-return vs projected/BE
TANGENT_TOL_SMOOTH = 1e-6         # relative Frobenius, smooth plastic states
YIELD_TOL = 1e-8                  # |q-fy|/fy on regular plastic steps
FLOW_TOL = 1e-8                   # relative plastic-flow direction residual
ALPHA_TOL = 1e-10                 # equivalent plastic strain agreement
SEED = 20261201                   # new documented seed (no archived 03b seed exists)
PERTURBATIONS = (1e-5, 1e-6, 1e-7, 1e-8, 1e-9, 1e-10)

A_MODAL = E / (3.0 * (1.0 - NU))   # mean-mode stiffness a = E/[3(1-nu)]
B_MODAL = E / (1.0 + NU)           # deviatoric/shear stiffness b = 2G
G_MOD = E / (2.0 * (1.0 + NU))
LAM3D = E * NU / ((1.0 + NU) * (1.0 - 2.0 * NU))

STRESS_ROWS = []
TANGENT_ROWS = []
STATE_ROWS = []
AUDIT = {}


def _modal(stress):
    return (0.5 * (stress[0] + stress[1]), 0.5 * (stress[0] - stress[1]), stress[2])


def _from_modal(modal):
    return (modal[0] + modal[1], modal[0] - modal[1], modal[2])


def modal_be_step(committed_stress, prev_strain, strain, committed_ep, committed_alpha):
    """One exact discrete backward-Euler step of the plane-stress J2 problem.

    Independent bisection solve (200 iterations, machine precision) of
    F(kappa) = m^2/(1+a k)^2 + 3(d^2+t^2)/(1+b k)^2 - fy^2 = 0.
    committed_ep is the 4-component tensor plastic strain (xx, yy, zz, xy).
    """
    trial = tuple(s + e for s, e in zip(committed_stress, ps_elastic(tuple(x - y for x, y in zip(strain, prev_strain)))))
    q_trial = q_of(trial)
    if q_trial <= FY:
        return {"stress": trial, "kappa": 0.0, "plastic": False,
                "dep": (0.0, 0.0, 0.0, 0.0), "dalpha": 0.0, "q_trial": q_trial}
    m, d, t = _modal(trial)
    ratio = q_trial / FY
    lo, hi = (ratio - 1.0) / B_MODAL, (ratio - 1.0) / A_MODAL
    for _ in range(200):
        kappa = 0.5 * (lo + hi)
        value = (m / (1.0 + A_MODAL * kappa)) ** 2 \
            + 3.0 * (d * d + t * t) / (1.0 + B_MODAL * kappa) ** 2
        if value > FY * FY:
            lo = kappa
        else:
            hi = kappa
    kappa = 0.5 * (lo + hi)
    rm, rb = 1.0 / (1.0 + A_MODAL * kappa), 1.0 / (1.0 + B_MODAL * kappa)
    m, d, t = m * rm, d * rb, t * rb
    dep = (kappa * (m / 3.0 + d), kappa * (m / 3.0 - d), -2.0 * kappa * m / 3.0, kappa * t)
    return {"stress": _from_modal((m, d, t)), "kappa": kappa, "plastic": True,
            "dep": dep, "dalpha": (2.0 / 3.0) * FY * kappa, "q_trial": q_trial}


def modal_be_history(history):
    """Detailed per-increment modal BE reference; stress matches stock_replay's."""
    stress, prev = (0.0, 0.0, 0.0), (0.0, 0.0, 0.0)
    ep, alpha = (0.0, 0.0, 0.0, 0.0), 0.0
    for strain in history:
        step = modal_be_step(stress, prev, strain, ep, alpha)
        prev = strain
        stress = step["stress"]
        ep = tuple(a + b for a, b in zip(ep, step["dep"]))
        alpha += step["dalpha"]
        yield {"strain": strain, "stress": stress, "kappa": step["kappa"],
               "plastic": step["plastic"], "ep": ep, "alpha": alpha,
               "dep": step["dep"], "q_trial": step["q_trial"]}


def _return_3d(eps6, ep6):
    """Independent 3D J2 radial return, perfect plasticity.

    Components 3..5 use tensorial shear (gamma/2), so stress shear = 2G*e_shear.
    """
    e = tuple(x - y for x, y in zip(eps6, ep6))
    tr = e[0] + e[1] + e[2]
    sig = [LAM3D * tr + 2.0 * G_MOD * e[0], LAM3D * tr + 2.0 * G_MOD * e[1],
           LAM3D * tr + 2.0 * G_MOD * e[2], 2.0 * G_MOD * e[3], 2.0 * G_MOD * e[4], 2.0 * G_MOD * e[5]]
    mean = (sig[0] + sig[1] + sig[2]) / 3.0
    s = [sig[i] - (mean if i < 3 else 0.0) for i in range(6)]
    q = math.sqrt(1.5 * (s[0] ** 2 + s[1] ** 2 + s[2] ** 2 + 2.0 * (s[3] ** 2 + s[4] ** 2 + s[5] ** 2)))
    if q <= FY:
        return sig, ep6, 0.0, False
    dl = (q - FY) / (3.0 * G_MOD)
    n = [1.5 * x / q for x in s]
    sig = [sig[i] - 2.0 * G_MOD * dl * n[i] for i in range(6)]
    ep = tuple(ep6[i] + dl * n[i] for i in range(6))
    return sig, ep, dl, True


def constrained_3d_history(history):
    """Independent constrained 3D reference: per increment a bisection solve of
    the out-of-plane strain enforcing final sigma_zz = 0 after the 3D return."""
    ep = (0.0,) * 6
    alpha = 0.0
    for ex, ey, gxy in history:
        def solve(ez):
            sig, ep_new, dl, plastic = _return_3d((ex, ey, ez, gxy / 2.0, 0.0, 0.0), ep)
            return sig, ep_new, dl, plastic
        ez_el = -NU / (1.0 - NU) * (ex + ey)
        lo, hi = ez_el - 1e-3, ez_el + 1e-3
        s_lo = solve(lo)[0][2]
        s_hi = solve(hi)[0][2]
        while s_lo * s_hi > 0.0:
            lo, hi = lo - (hi - lo), hi + (hi - lo)
            s_lo, s_hi = solve(lo)[0][2], solve(hi)[0][2]
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if solve(lo)[0][2] * solve(mid)[0][2] <= 0.0:
                hi = mid
            else:
                lo = mid
        sig, ep, dl, plastic = solve(0.5 * (lo + hi))
        alpha += dl
        yield {"strain": (ex, ey, gxy), "stress": (sig[0], sig[1], sig[3]),
               "sigma_zz": sig[2], "ep": ep, "alpha": alpha, "plastic": plastic}


def solve_uniaxial_stress(ex_target):
    """Transverse strain giving sigma_yy = 0 under the modal BE map (bisection)."""
    def sigma_y(ey):
        return next(iter(modal_be_history([(ex_target, ey, 0.0)])))["stress"][1]
    lo, hi = -0.005, 0.0005
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if sigma_y(lo) * sigma_y(mid) <= 0.0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def build_histories():
    ey_uniax = solve_uniaxial_stress(0.002)
    ramp8 = [(0.002 * i / 8, 0.0, 0.0) for i in range(1, 9)]
    rng = random.Random(SEED)
    random_path = [(rng.uniform(-4e-4, 4e-4), rng.uniform(-4e-4, 4e-4),
                    rng.uniform(-4e-4, 4e-4)) for _ in range(60)]
    histories = {
        "elastic": [(0.0005, -0.0002, 0.0003)],
        "uniaxial_strain_s235": [(0.002, 0.0, 0.0)],
        "uniaxial_stress": [(0.002, ey_uniax, 0.0)],
        "uniaxial_stress_ramp": [(0.0005 * k, ey_uniax * k / 4, 0.0) for k in range(1, 5)],
        "pure_shear": [(0.0, 0.0, 0.004)],
        "equibiaxial_tension": [(0.002, 0.002, 0.0)],
        "equibiaxial_compression": [(-0.002, -0.002, 0.0)],
        "mixed_normal_shear": [(0.002, -0.0003, 0.0015)],
        "nonproportional": [(0.002, 0.0, 0.0), (0.0014, 0.0012, -0.003)],
        "reversal": [(0.002, 0.0, 0.0), (0.001, 0.0005, 0.001), (-0.001, 0.0, 0.0)],
        "unload_reload": [(0.002, 0.0, 0.0), (0.0018, 0.0, 0.0), (0.0025, 0.0005, 0.0005)],
        "elastic_plastic_transitions": [(0.001, 0.0, 0.0), (0.002, 0.0, 0.0), (0.0015, 0.0, 0.0),
                                        (0.0022, 0.0002, 0.0002), (0.0021, 0.0002, 0.0002),
                                        (0.0023, 0.0001, 0.0001)],
        "uniaxial_strain_ramp8": ramp8,
        "large_increment": [(0.02, 0.005, 0.01)],
        "random_seeded": random_path,
    }
    return histories, ey_uniax


def native_history(name, history, hardening=0.0):
    """Run a native law over a committed history; return per-increment records."""
    point = MaterialPoint(name, hardening if name == "j2" else 0.0)
    records = []
    for strain in history:
        stress, tangent = point.evaluate(strain, commit=True)
        rec = {"strain": strain, "stress": stress, "tangent": tangent,
               "alpha": point.law.GetValue(SCL.SHELL_CL_EQUIVALENT_PLASTIC_STRAIN)}
        if name == "j2":
            rec["substeps"] = point.law.GetValue(SCL.SHELL_CL_LOCAL_SUBSTEP_COUNT)
            rec["return_iters"] = point.law.GetValue(SCL.SHELL_CL_LOCAL_RETURN_ITERATIONS)
            rec["fallback"] = point.law.GetValue(SCL.SHELL_CL_TANGENT_FALLBACK_USED)
            rec["ps_residual"] = point.law.GetValue(SCL.SHELL_CL_PLANE_STRESS_RESIDUAL)
            rec["yield_residual"] = point.law.GetValue(SCL.SHELL_CL_YIELD_RESIDUAL)
            try:
                rec["ep_vector"] = tuple(point.law.GetValue(SCL.SHELL_CL_PLASTIC_STRAIN_VECTOR)[i] for i in range(3))
            except Exception:
                rec["ep_vector"] = None
        else:
            rec["ep_vector"] = tuple(point.law.GetValue(SCL.SHELL_CL_PLASTIC_STRAIN_VECTOR)[i] for i in range(3))
        records.append(rec)
    return records


def stress_comparison_data():
    """Projected and constrained native laws vs modal BE and constrained 3D refs."""
    if STRESS_ROWS:
        return STRESS_ROWS
    histories, ey_uniax = build_histories()
    for case, history in histories.items():
        reference = list(modal_be_history(history))
        reference3d = list(constrained_3d_history(history))
        # Cross-check the two independent references against stock_replay's BE.
        coarse = [step.stress for step in modal_backward_euler(history)]
        for ref, other in zip(reference, coarse, strict=True):
            assert max(abs(x - y) for x, y in zip(ref["stress"], other)) < 1e-9
        projected = native_history("projected", history)
        constrained = native_history("j2", history)
        for i, (ref, ref3, nat, con) in enumerate(zip(reference, reference3d, projected, constrained), 1):
            q_nat = q_of(nat["stress"])
            q_ref = q_of(ref["stress"])
            err_proj = max(abs(x - y) for x, y in zip(nat["stress"], ref["stress"]))
            err_con = max(abs(x - y) for x, y in zip(con["stress"], ref["stress"]))
            err_con3d = max(abs(x - y) for x, y in zip(con["stress"], ref3["stress"]))
            err_ref3d = max(abs(x - y) for x, y in zip(nat["stress"], ref3["stress"]))
            flow = None
            if ref["plastic"]:
                dep_eng = (ref["dep"][0], ref["dep"][1], 2.0 * ref["dep"][3])
                flow = flow_diagnostics(dep_eng, ref["stress"])["r_flow_euclidean_relative"]
            STRESS_ROWS.append({
                "case": case, "increment": i, "strain": nat["strain"],
                "projected_stress": nat["stress"], "reference_stress": ref["stress"],
                "constrained_stress": con["stress"], "reference3d_stress": ref3["stress"],
                "err_projected_mpa": err_proj, "rel_err_projected": err_proj / FY,
                "err_constrained_mpa": err_con, "err_constrained_vs_3d_mpa": err_con3d,
                "err_projected_vs_3d_mpa": err_ref3d,
                "q_native": q_nat, "yield_residual": abs(q_nat - FY) / FY if ref["plastic"] else 0.0,
                "flow_residual": flow or 0.0, "kappa": ref["kappa"],
                "alpha_native": nat["alpha"], "alpha_reference": ref["alpha"],
                "alpha_error": abs(nat["alpha"] - ref["alpha"]),
                "alpha_constrained": con["alpha"],
                "substeps": con.get("substeps", 0), "return_iters": con.get("return_iters", 0),
                "tangent_fallback": con.get("fallback", 0),
                "ps_residual": con.get("ps_residual", 0.0), "yield_residual_var": con.get("yield_residual", 0.0),
                "sigma_zz_reference": ref3["sigma_zz"],
            })
    return STRESS_ROWS


def tangent_states():
    """(name, committed history, evaluation strain) tangent test states."""
    return [
        ("elastic_virgin", [], (0.0005, -0.0002, 0.0003)),
        ("plastic_virgin", [], (0.002, 0.0, 0.0)),
        ("plastic_nonvirgin", [(0.002, 0.0, 0.0)], (0.0025, 0.0005, 0.0005)),
        ("mixed_nonproportional", [(0.002, 0.0, 0.0), (0.0014, 0.0012, -0.003)], (0.0018, 0.001, -0.002)),
        ("after_unload_reload", [(0.002, 0.0, 0.0), (0.0018, 0.0, 0.0)], (0.0022, 0.0001, 0.0002)),
        ("near_transition_elastic", [], (0.0011, 0.0, 0.0)),
        ("near_transition_plastic", [], (0.0012, 0.0, 0.0)),
    ]


def fresh_point(history, strain=None):
    """New projected-law instance with the committed history applied."""
    point = MaterialPoint("projected")
    for s in history:
        point.evaluate(s, commit=True)
    if strain is not None:
        point.evaluate(strain)
    return point


def continuum_tangent(stress):
    """Continuum elastoplastic tangent (negative control) in engineering Voigt."""
    c = E / (1.0 - NU * NU)
    de = ((c, c * NU, 0.0), (c * NU, c, 0.0), (0.0, 0.0, G_MOD))
    b = flow_gradient(stress)
    db = [sum(de[i][k] * b[k] for k in range(3)) for i in range(3)]
    denom = sum(b[i] * db[i] for i in range(3))
    return tuple(tuple(de[i][j] - db[i] * db[j] / denom for j in range(3)) for i in range(3))


def frobenius(a, b):
    return math.sqrt(sum((a[i][j] - b[i][j]) ** 2 for i in range(3) for j in range(3)))


def tangent_comparison_data():
    if TANGENT_ROWS:
        return TANGENT_ROWS
    for name, history, strain in tangent_states():
        base = fresh_point(history, strain)
        tangent = base.evaluate(strain)[1]
        stress = base.evaluate(strain)[0]
        alpha_before = base.law.GetValue(SCL.SHELL_CL_EQUIVALENT_PLASTIC_STRAIN)
        asym = max(abs(tangent[i][j] - tangent[j][i]) for i in range(3) for j in range(3))
        norm_t = frobenius(tangent, ((0.0,) * 3,) * 3)
        cont = continuum_tangent(stress)
        for h in PERTURBATIONS:
            fd = [[0.0] * 3 for _ in range(3)]
            for j in range(3):
                plus = list(strain)
                minus = list(strain)
                plus[j] += h
                minus[j] -= h
                sp = fresh_point(history, tuple(plus)).evaluate(tuple(plus))[0]
                sm = fresh_point(history, tuple(minus)).evaluate(tuple(minus))[0]
                for i in range(3):
                    fd[i][j] = (sp[i] - sm[i]) / (2.0 * h)
            fd = tuple(tuple(row) for row in fd)
            abs_err = max(abs(tangent[i][j] - fd[i][j]) for i in range(3) for j in range(3))
            rel = frobenius(tangent, fd) / max(norm_t, 1.0)
            cont_rel = frobenius(cont, fd) / max(norm_t, 1.0)
            TANGENT_ROWS.append({
                "state": name, "h": h, "max_abs_err_mpa": abs_err,
                "rel_frobenius": rel, "tangent_norm": norm_t, "asymmetry": asym,
                "continuum_rel_frobenius": cont_rel, "alpha": alpha_before,
                "q": q_of(stress),
            })
        # State isolation: perturbed evaluations must not touch the committed state.
        assert base.law.GetValue(SCL.SHELL_CL_EQUIVALENT_PLASTIC_STRAIN) == alpha_before
        again = base.evaluate(strain)[0]
        assert again == stress
    return TANGENT_ROWS


def record_state(scenario, check, outcome, detail=""):
    STATE_ROWS.append({"scenario": scenario, "check": check, "outcome": outcome, "detail": detail})


def state_management_data():
    if STATE_ROWS:
        return STATE_ROWS
    target = (0.002, 0.0, 0.0)
    other = (0.0014, 0.0012, -0.003)

    # 1. Repeated identical trial evaluation.
    p = MaterialPoint("projected")
    s1, _ = p.evaluate(target)
    s2, _ = p.evaluate(target)
    a = p.law.GetValue(SCL.SHELL_CL_EQUIVALENT_PLASTIC_STRAIN)
    record_state("1_repeated_trial", "identical stress", "PASS" if s1 == s2 else "FAIL", f"{s1}")
    record_state("1_repeated_trial", "committed alpha unchanged", "PASS" if a == 0.0 else "FAIL", f"alpha={a}")

    # 2. Trial A then trial B without committing A.
    p = MaterialPoint("projected")
    sa, _ = p.evaluate(target)
    sb, _ = p.evaluate(other)
    ra = next(iter(modal_be_history([target])))["stress"]
    rb = next(iter(modal_be_history([other])))["stress"]
    ok = max(abs(x - y) for x, y in zip(sa, ra)) < 1e-9 and max(abs(x - y) for x, y in zip(sb, rb)) < 1e-9
    record_state("2_trial_A_then_B", "both trials match virgin reference", "PASS" if ok else "FAIL",
                 f"max err A={max(abs(x - y) for x, y in zip(sa, ra)):.3g}, B={max(abs(x - y) for x, y in zip(sb, rb)):.3g}")
    record_state("2_trial_A_then_B", "committed alpha still zero", "PASS" if p.law.GetValue(SCL.SHELL_CL_EQUIVALENT_PLASTIC_STRAIN) == 0.0 else "FAIL")

    # 3. Rejected trial B, then original trial A, committed.
    p = MaterialPoint("projected")
    p.evaluate(other)  # rejected
    sa, _ = p.evaluate(target)
    p.evaluate(target, commit=True)
    p2 = MaterialPoint("projected")
    sa2, _ = p2.evaluate(target, commit=True)
    ok = sa == sa2 and p.law.GetValue(SCL.SHELL_CL_EQUIVALENT_PLASTIC_STRAIN) == p2.law.GetValue(SCL.SHELL_CL_EQUIVALENT_PLASTIC_STRAIN)
    record_state("3_rejected_then_commit", "commit equals clean single commit", "PASS" if ok else "FAIL")

    # 4. Multiple trials then one finalize of the last.
    p = MaterialPoint("projected")
    for s in (target, other, (0.001, 0.0005, 0.001)):
        p.evaluate(s)
    p.evaluate(other, commit=True)
    ref = next(iter(modal_be_history([other])))
    ok = max(abs(x - y) for x, y in zip(p.evaluate(other)[0], ref["stress"])) < 1e-9
    record_state("4_multi_trial_single_finalize", "committed state is last finalized strain", "PASS" if ok else "FAIL")

    # 5. Unloading from a committed plastic state.
    p = MaterialPoint("projected")
    s_pl, _ = p.evaluate(target, commit=True)
    alpha_pl = p.law.GetValue(SCL.SHELL_CL_EQUIVALENT_PLASTIC_STRAIN)
    s_un, _ = p.evaluate((0.0018, 0.0, 0.0), commit=True)
    expected = tuple(x + y for x, y in zip(s_pl, ps_elastic((-0.0002, 0.0, 0.0))))
    ok = max(abs(x - y) for x, y in zip(s_un, expected)) < 1e-9 and p.law.GetValue(SCL.SHELL_CL_EQUIVALENT_PLASTIC_STRAIN) == alpha_pl
    record_state("5_unload", "elastic unloading, alpha frozen", "PASS" if ok else "FAIL",
                 f"max err={max(abs(x - y) for x, y in zip(s_un, expected)):.3g}")

    # 6. Reloading after unloading.
    s_re, _ = p.evaluate((0.0026, 0.0, 0.0), commit=True)
    alpha_re = p.law.GetValue(SCL.SHELL_CL_EQUIVALENT_PLASTIC_STRAIN)
    ok = alpha_re > alpha_pl and abs(q_of(s_re) - FY) / FY < YIELD_TOL
    record_state("6_reload", "plastic reloading on yield surface", "PASS" if ok else "FAIL",
                 f"alpha {alpha_pl:.6g} -> {alpha_re:.6g}, q={q_of(s_re):.9g}")

    # 7/8/9. Response-flag combinations.
    def flagged(name, flags, strain):
        p = MaterialPoint(name)
        options = KM.Flags()
        for flag in (KM.ConstitutiveLaw.USE_ELEMENT_PROVIDED_STRAIN,
                     KM.ConstitutiveLaw.COMPUTE_STRESS,
                     KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR):
            options.Set(flag, flag in flags)
        p.parameters.SetOptions(options)
        p.evaluate(strain)
        return p
    p = flagged("projected", {KM.ConstitutiveLaw.USE_ELEMENT_PROVIDED_STRAIN, KM.ConstitutiveLaw.COMPUTE_STRESS}, target)
    s_only = tuple(p.stress[i] for i in range(3))
    p = flagged("projected", {KM.ConstitutiveLaw.USE_ELEMENT_PROVIDED_STRAIN, KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR}, target)
    t_only = tuple(tuple(p.tangent[i, j] for j in range(3)) for i in range(3))
    s_t_only = tuple(p.stress[i] for i in range(3))
    # A tangent-only call must not write the stress vector: poison it first.
    p2 = MaterialPoint("projected")
    options = KM.Flags()
    for flag in (KM.ConstitutiveLaw.USE_ELEMENT_PROVIDED_STRAIN, KM.ConstitutiveLaw.COMPUTE_STRESS,
                 KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR):
        options.Set(flag, flag in {KM.ConstitutiveLaw.USE_ELEMENT_PROVIDED_STRAIN, KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR})
    p2.parameters.SetOptions(options)
    for i in range(3):
        p2.stress[i] = -777.0
    p2.evaluate(target)
    s_t_only = tuple(p2.stress[i] for i in range(3))
    p = flagged("projected", {KM.ConstitutiveLaw.USE_ELEMENT_PROVIDED_STRAIN, KM.ConstitutiveLaw.COMPUTE_STRESS,
                              KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR}, target)
    s_both, t_both = p.evaluate(target)
    ok = max(abs(x - y) for x, y in zip(s_only, s_both)) < 1e-12 \
        and max(abs(t_only[i][j] - t_both[i][j]) for i in range(3) for j in range(3)) < 1e-9
    record_state("7_stress_only", "stress matches combined call", "PASS" if ok else "FAIL", f"{s_only}")
    t_match = max(abs(t_only[i][j] - t_both[i][j]) for i in range(3) for j in range(3))
    record_state("8_tangent_only", "tangent matches combined; stress vector not written",
                 "PASS" if t_match < 1e-9 and s_t_only == (-777.0, -777.0, -777.0) else "FAIL",
                 f"tangent max diff={t_match:.3g}; stress vector under tangent-only = {s_t_only} (poison value retained: law writes stress only under COMPUTE_STRESS)")
    ok9 = max(abs(x - y) for x, y in zip(s_both, s_only)) < 1e-12 \
        and max(abs(t_only[i][j] - t_both[i][j]) for i in range(3) for j in range(3)) < 1e-9
    record_state("9_combined", "stress+tangent consistent", "PASS" if ok9 else "FAIL")

    # 10. Clone isolation.
    p = MaterialPoint("projected")
    clone = p.law.Clone()
    clone.InitializeMaterial(p.props, p.geometry, p.shape)
    p.evaluate(target, commit=True)
    a_main = p.law.GetValue(SCL.SHELL_CL_EQUIVALENT_PLASTIC_STRAIN)
    a_clone = clone.GetValue(SCL.SHELL_CL_EQUIVALENT_PLASTIC_STRAIN)
    ok = a_main > 0.0 and a_clone == 0.0
    record_state("10_clone", "clone independent of source commit", "PASS" if ok else "FAIL",
                 f"main alpha={a_main:.6g}, clone alpha={a_clone}")
    return STATE_ROWS


def shell_audit():
    if AUDIT:
        return AUDIT
    elements = {"CSDSG3ThickShellLinearElement3D3N": 3, "CSDSG3ThickShellCorotationalElement3D3N": 3,
                "MITCThickShellElement3D4N": 4, "MITCThickShellCorotationalElement3D4N": 4}
    AUDIT["elements"] = {}
    for name, nnodes in elements.items():
        try:
            model = KM.Model()
            mp = model.CreateModelPart("audit")
            mp.ProcessInfo.SetValue(KM.DOMAIN_SIZE, 3)
            props = mp.CreateNewProperties(1)
            for i in range(nnodes):
                mp.CreateNewNode(i + 1, float(i), 0.0, 0.0)
            mp.CreateNewElement(name, 1, list(range(1, nnodes + 1)), props)
            AUDIT["elements"][name] = "registered (runtime CreateNewElement)"
        except Exception as exc:
            AUDIT["elements"][name] = f"NOT registered: {str(exc).splitlines()[0]}"
    if KM.KratosGlobals.HasConstitutiveLaw("ThicknessIntegratedIsotropicConstitutiveLaw"):
        wrapper = KM.KratosGlobals.GetConstitutiveLaw("ThicknessIntegratedIsotropicConstitutiveLaw")
        AUDIT["wrapper"] = f"registered: {wrapper.Info()}"
    else:
        AUDIT["wrapper"] = "NOT registered"
    for law_name in ("PlaneStressJ2ProjectedLaw", "PlaneStressJ2ElastoPlasticLaw"):
        AUDIT[f"law_{law_name}"] = ("registered" if KM.KratosGlobals.HasConstitutiveLaw(law_name)
                                    else "NOT registered")
        point = MaterialPoint("projected" if "Projected" in law_name else "j2")
        stress, tangent = point.evaluate((0.001, 0.0, 0.0))
        AUDIT[f"interface_{law_name}"] = {
            "strain_size": len(point.strain), "stress_size": len(stress),
            "tangent_shape": (len(tangent), len(tangent[0])),
            "has_clone": hasattr(point.law, "Clone"),
            "has_equivalent_plastic_strain": point.law.Has(SCL.SHELL_CL_EQUIVALENT_PLASTIC_STRAIN),
        }
    return AUDIT


class TestProjectedQualification(unittest.TestCase):
    maxDiff = None

    def test_s235_reference_increment(self):
        """Virgin increment (0.002,0,0): published projected BE values."""
        ref = next(iter(modal_be_history([(0.002, 0.0, 0.0)])))
        published = (269.24711778, 105.39186073, 0.0)
        for got, want in zip(ref["stress"], published, strict=True):
            self.assertAlmostEqual(got, want, delta=1e-7)
        self.assertAlmostEqual(q_of(ref["stress"]), FY, delta=1e-9)
        self.assertAlmostEqual(ref["kappa"], 6.015418427215e-6, delta=1e-18)
        stress, _ = MaterialPoint("projected").evaluate((0.002, 0.0, 0.0), commit=True)
        for got, want in zip(stress, ref["stress"], strict=True):
            self.assertAlmostEqual(got, want, delta=STRESS_TOL_PROJECTED)

    def test_projected_stress_qualification(self):
        rows = stress_comparison_data()
        worst = max(rows, key=lambda r: r["err_projected_mpa"])
        for row in rows:
            self.assertLessEqual(row["err_projected_mpa"], STRESS_TOL_PROJECTED,
                                 msg=f"{row['case']} inc {row['increment']}")
            self.assertLessEqual(row["yield_residual"], YIELD_TOL,
                                 msg=f"{row['case']} inc {row['increment']}")
            self.assertLessEqual(row["flow_residual"], FLOW_TOL,
                                 msg=f"{row['case']} inc {row['increment']}")
            self.assertLessEqual(row["alpha_error"], ALPHA_TOL,
                                 msg=f"{row['case']} inc {row['increment']}")
        print(f"\nprojected stress: {len(rows)} increments, worst max-abs error "
              f"{worst['err_projected_mpa']:.3g} MPa at {worst['case']} inc {worst['increment']}")

    def test_constrained_3d_comparison(self):
        rows = stress_comparison_data()
        worst = max(rows, key=lambda r: r["err_constrained_mpa"])
        substepped = [r for r in rows if r["substeps"] > 1]
        fallbacks = [r for r in rows if r["tangent_fallback"]]
        for row in rows:
            self.assertLessEqual(row["err_constrained_mpa"], STRESS_TOL_CONSTRAINED,
                                 msg=f"{row['case']} inc {row['increment']}")
            self.assertLessEqual(row["err_constrained_vs_3d_mpa"], STRESS_TOL_CONSTRAINED,
                                 msg=f"{row['case']} inc {row['increment']} vs 3D ref")
        print(f"\nconstrained H=0: {len(rows)} increments, worst max-abs error "
              f"{worst['err_constrained_mpa']:.3g} MPa at {worst['case']} inc {worst['increment']}; "
              f"substepped increments: {len(substepped)}, tangent fallbacks: {len(fallbacks)}")

    def test_stock_comparison(self):
        """Stock law: archived-config consistency plus scheme distinction."""
        # Configuration consistency: re-run stock on archived Task 01 strains.
        for case in archived_cases():
            strains = case.strains
            stresses, _ = stock_wheel(strains)
            for got, want in zip(stresses, case.stock, strict=True):
                self.assertLessEqual(max(abs(x - y) for x, y in zip(got, want)), 1e-6,
                                     msg=f"archived {case.name} N={len(strains)}")
        # Scheme distinction: stock finite-step flow vs exact discrete BE, like N.
        errors = {}
        for n in CONTROL_STEPS:
            history = list(strain_history(PATHS["s235"], n))
            stock = stock_wheel(history)[0]
            reference = [s["stress"] for s in modal_be_history(history)]
            errors[n] = max(max(abs(x - y) for x, y in zip(s, r)) for s, r in zip(stock, reference))
        refined = [s["stress"] for s in modal_be_history(list(strain_history(PATHS["s235"], REFINED_STEPS)))]
        fine_err = max(max(abs(x - y) for x, y in zip(s, refined[i * REFINED_STEPS // n - 1]))
                       for i, s in enumerate(stock_wheel(list(strain_history(PATHS["s235"], n)))[0], 1))
        for n, err in errors.items():
            print(f"stock vs exact BE, N={n}: max-abs {err:.6g} MPa")
        self.assertGreater(errors[1], 1e-3)          # stock N=1 is not exact BE
        self.assertLess(errors[256], errors[1])       # refinement reduces the gap
        self.assertLess(fine_err, errors[1])

    def test_tangent_finite_difference(self):
        rows = tangent_comparison_data()
        smooth_plastic = [r for r in rows if r["state"] in
                          ("plastic_virgin", "plastic_nonvirgin", "mixed_nonproportional", "after_unload_reload")]
        for state in ("plastic_virgin", "plastic_nonvirgin", "mixed_nonproportional", "after_unload_reload"):
            best = min(r["rel_frobenius"] for r in smooth_plastic if r["state"] == state)
            self.assertLessEqual(best, TANGENT_TOL_SMOOTH, msg=state)
            asym = max(r["asymmetry"] for r in rows if r["state"] == state)
            self.assertLessEqual(asym, 1e-6 * max(1.0, max(r["tangent_norm"] for r in rows if r["state"] == state)))
        elastic = [r for r in rows if r["state"] == "elastic_virgin"]
        self.assertLessEqual(min(r["rel_frobenius"] for r in elastic), 1e-9)
        print("\ntangent FD (best h per state):")
        for state in dict.fromkeys(r["state"] for r in rows):
            state_rows = [r for r in rows if r["state"] == state]
            best = min(state_rows, key=lambda r: r["rel_frobenius"])
            print(f"  {state:26s} relFrob={best['rel_frobenius']:.3g} at h={best['h']:g}, "
                  f"continuum relFrob={best['continuum_rel_frobenius']:.3g}")

    def test_tangent_negative_control(self):
        """Continuum tangent must be distinguishable from the FD derivative of
        the discrete map on representative finite plastic increments."""
        rows = tangent_comparison_data()
        for state in ("plastic_virgin", "plastic_nonvirgin"):
            best_fd = min(r["rel_frobenius"] for r in rows if r["state"] == state)
            cont = min(r["continuum_rel_frobenius"] for r in rows if r["state"] == state)
            self.assertLessEqual(best_fd, TANGENT_TOL_SMOOTH)
            self.assertGreater(cont, 10.0 * TANGENT_TOL_SMOOTH,
                               msg=f"continuum tangent indistinguishable at {state}")
            print(f"negative control {state}: algorithmic best {best_fd:.3g} vs continuum {cont:.3g}")

    def test_state_management(self):
        rows = state_management_data()
        for row in rows:
            self.assertEqual(row["outcome"], "PASS", msg=f"{row['scenario']}: {row['check']}")
        print(f"\nstate management: {len(rows)} checks, all PASS")

    def test_shell_interface_audit(self):
        audit = shell_audit()
        for name, status in audit["elements"].items():
            self.assertTrue(status.startswith("registered"), msg=f"{name}: {status}")
        self.assertTrue(str(audit["wrapper"]).startswith("registered"))
        for key in ("interface_PlaneStressJ2ProjectedLaw", "interface_PlaneStressJ2ElastoPlasticLaw"):
            self.assertEqual(audit[key]["strain_size"], 3)
            self.assertEqual(audit[key]["stress_size"], 3)
            self.assertEqual(audit[key]["tangent_shape"], (3, 3))
        print(f"\nshell audit: {json.dumps(audit['elements'])}; wrapper {audit['wrapper']}")


def export_results():
    RESULTS.mkdir(parents=True, exist_ok=True)
    stress_fields = ["case", "increment", "strain", "projected_stress", "reference_stress",
                     "constrained_stress", "reference3d_stress", "err_projected_mpa",
                     "rel_err_projected", "err_constrained_mpa", "err_constrained_vs_3d_mpa",
                     "err_projected_vs_3d_mpa", "q_native", "yield_residual", "flow_residual",
                     "kappa", "alpha_native", "alpha_reference", "alpha_error", "alpha_constrained",
                     "substeps", "return_iters", "tangent_fallback", "ps_residual",
                     "yield_residual_var", "sigma_zz_reference"]
    with (RESULTS / "stress_comparison.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=stress_fields, lineterminator="\n")
        writer.writeheader()
        for row in stress_comparison_data():
            writer.writerow(row)
    tangent_fields = ["state", "h", "max_abs_err_mpa", "rel_frobenius", "tangent_norm",
                      "asymmetry", "continuum_rel_frobenius", "alpha", "q"]
    with (RESULTS / "tangent_comparison.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=tangent_fields, lineterminator="\n")
        writer.writeheader()
        for row in tangent_comparison_data():
            writer.writerow(row)
    with (RESULTS / "state_management.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=["scenario", "check", "outcome", "detail"], lineterminator="\n")
        writer.writeheader()
        for row in state_management_data():
            writer.writerow(row)

    def sha(path):
        return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()

    km = KM.KratosGlobals
    libs = sorted(p.name for p in (ROOT / ".build/install/libs").glob("*.so")) if (ROOT / ".build/install/libs").exists() else []
    metadata = {
        "task": "03b native plane-stress J2 constitutive qualification",
        "kratos_version": KM.Kernel.Version(),
        "kratos_pin": "96bad120e292818e24589cb5edc5a1237c89c550 v10.4.3 Release",
        "environment": "stock Core + rebuilt pinned Release install (no library interposition); "
                       "ShellConstitutiveLawsApplication staging extension from .build/install/libs",
        "python": sys.version,
        "platform": platform.platform(),
        "application_modules": {
            name: Path(getattr(sys.modules[name], "__file__")).as_posix()
            for name in ("KratosMultiphysics", "KratosMultiphysics.StructuralMechanicsApplication",
                         "KratosMultiphysics.ConstitutiveLawsApplication",
                         "KratosMultiphysics.ShellConstitutiveLawsApplication")
        },
        "shared_libraries": libs,
        "material": {"YOUNG_MODULUS_MPa": E, "POISSON_RATIO": NU, "YIELD_STRESS_MPa": FY,
                     "isotropic_hardening_MPa": 0.0,
                     "convention": "strain=[exx,eyy,gamma_xy] engineering shear; stress=[sxx,syy,tauy]"},
        "random_seed": SEED,
        "reference": "verification.stock_replay.modal_backward_euler (bisection) + tests.test_projected_qualification "
                     "modal_be_history (200-iteration bisection) + independent constrained 3D radial return",
        "acceptance": {"projected_stress_abs_MPa": STRESS_TOL_PROJECTED,
                       "constrained_stress_abs_MPa": STRESS_TOL_CONSTRAINED,
                       "tangent_smooth_rel_frobenius": TANGENT_TOL_SMOOTH,
                       "yield_residual": YIELD_TOL, "flow_residual": FLOW_TOL, "alpha": ALPHA_TOL},
        "histories": sorted(build_histories()[0]),
        "perturbations": list(PERTURBATIONS),
        "shell_audit": shell_audit(),
        "reproduction": "wsl bash scripts/run_projected_qualification.sh (Debian WSL2, pinned install)",
        "sha256": {p.name: sha(p) for p in sorted(RESULTS.glob("*.csv"))},
    }
    (RESULTS / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")


def main():
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(TestProjectedQualification)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    if result.wasSuccessful():
        export_results()
        print(f"\nWrote {sorted(p.name for p in RESULTS.glob('*'))}")
        return 0
    return 1


if __name__ == "__main__":
    sys.exit(main())
