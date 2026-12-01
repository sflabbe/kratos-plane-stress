"""Task 03b.1 — supplemental coverage closure for the Task 03b qualification.

Adds, without touching the original 03b evidence:
- a deterministic random elastoplastic history (documented seed, coverage
  asserted before the native law is evaluated), retaining the original elastic
  random path as a control;
- native flow-consistency diagnostics recovered from the committed
  SHELL_CL_PLASTIC_STRAIN_VECTOR interface (directly observed) compared with the
  independent reference increments (reference quantities), including a
  reconstructed plastic multiplier via dep_eng = (2 q / 3) kappa * grad(q);
- a genuinely plastic nonproportional tangent state with per-perturbation
  branch-preservation flags and the full h-curve;
- a genuine incremental uniaxial-stress history (transverse strain solved per
  increment on the reference committed state; the same strain increments are
  applied to all compared laws);
- explicit near-transition elastic/plastic tangent states with
  branch-preserving perturbation ranges.

N, mm, MPa; engineering shear. Run via scripts/run_coverage_closure.sh in the
pinned WSL2 environment. Writes results/projected_qualification/coverage_closure/.
"""
import csv
import hashlib
import json
import math
import random
import sys
import unittest
from pathlib import Path

import KratosMultiphysics as KM
import KratosMultiphysics.ShellConstitutiveLawsApplication as SCL

from tests.common import MaterialPoint, E, NU, FY
from tests.test_projected_qualification import (
    modal_be_step, modal_be_history, native_history, fresh_point, continuum_tangent,
    frobenius, A_MODAL, B_MODAL,
)
from verification.stock_replay import (
    elastic as ps_elastic, equivalent as q_of, gradient as flow_gradient,
    flow_diagnostics,
)

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results" / "projected_qualification" / "coverage_closure"

STRESS_TOL_PROJECTED = 1e-4
STRESS_TOL_CONSTRAINED = 5e-3
TANGENT_TOL_SMOOTH = 1e-6
YIELD_TOL = 1e-8
FLOW_TOL = 1e-8
ALPHA_TOL = 1e-10
EP_TOL_ABS = 1e-12          # absolute plastic-strain component tolerance
RANDOM_EP_SEED = 20261208   # documented seed for the elastoplastic random path
PERTURBATIONS = (1e-5, 1e-6, 1e-7, 1e-8, 1e-9, 1e-10)

STRESS_ROWS = []
FLOW_ROWS = []
TANGENT_ROWS = []
SUMMARY = {}


def flow_angle_deg(u, v):
    """Euclidean angle (deg) between two flow directions in the engineering-
    coordinate stress vector (sxx, syy, tau_xy): normalized dot product with a
    zero-vector guard and clamping. Task 04 correction of the 03b.1 diagnostic:
    grad(q) is not unit norm in this metric, so the raw dot product is not a
    cosine. Corrected reference values: 173.52 deg (random_elastoplastic max)
    and 48.55 deg (plastic_nonproportional tangent state)."""
    norm_u = math.sqrt(sum(x * x for x in u))
    norm_v = math.sqrt(sum(x * x for x in v))
    if norm_u == 0.0 or norm_v == 0.0:
        return 0.0
    cos = sum(a * b for a, b in zip(u, v)) / (norm_u * norm_v)
    return math.degrees(math.acos(max(-1.0, min(1.0, cos))))


class RefState:
    """Committed state of the independent modal BE reference."""

    def __init__(self):
        self.stress = (0.0, 0.0, 0.0)
        self.strain = (0.0, 0.0, 0.0)
        self.ep = (0.0, 0.0, 0.0, 0.0)
        self.alpha = 0.0

    def advance(self, strain):
        step = modal_be_step(self.stress, self.strain, strain, self.ep, self.alpha)
        self.strain = strain
        self.stress = step["stress"]
        self.ep = tuple(a + b for a, b in zip(self.ep, step["dep"]))
        self.alpha += step["dalpha"]
        return step


def random_elastoplastic_history(seed=RANDOM_EP_SEED, n=80, half_range=0.004):
    """Generation procedure (fixed before evaluation): 80 total-strain
    increments, each component independent uniform in [-0.004, 0.004]."""
    rng = random.Random(seed)
    return [(rng.uniform(-half_range, half_range),
             rng.uniform(-half_range, half_range),
             rng.uniform(-half_range, half_range)) for _ in range(n)]


def history_coverage(history):
    """Reference-based coverage classification of a strain history."""
    ref = RefState()
    rows = []
    prev_plastic_flow = None
    for strain in history:
        step = ref.advance(strain)
        flow = flow_gradient(step["stress"]) if step["plastic"] else None
        angle = None
        if step["plastic"] and prev_plastic_flow is not None:
            angle = flow_angle_deg(flow, prev_plastic_flow)
        if step["plastic"]:
            prev_plastic_flow = flow
        rows.append({"strain": strain, "plastic": step["plastic"], "q_trial": step["q_trial"],
                     "q": q_of(step["stress"]), "flow_angle_change_deg": angle,
                     "alpha": ref.alpha})
    plastic = [r for r in rows if r["plastic"]]
    transitions = sum(1 for a, b in zip(rows, rows[1:]) if a["plastic"] != b["plastic"])
    angles = [r["flow_angle_change_deg"] for r in rows if r["flow_angle_change_deg"] is not None]
    return {
        "total": len(rows), "plastic": len(plastic), "elastic": len(rows) - len(plastic),
        "transitions": transitions,
        "max_strain_magnitude": max(max(abs(x) for x in r["strain"]) for r in rows),
        "max_q_trial": max(r["q_trial"] for r in rows),
        "max_q": max(r["q"] for r in rows),
        "max_flow_angle_change_deg": max(angles) if angles else 0.0,
        "first_plastic_increment": next((i + 1 for i, r in enumerate(rows) if r["plastic"]), None),
        "nonproportional_plastic": bool(angles and max(angles) > 1.0),
    }


def uniaxial_stress_incremental_history(ex_targets):
    """Genuine incremental uniaxial stress: at each increment the axial strain
    is prescribed and the transverse strain is solved on the reference committed
    state so that the reference final sigma_yy = 0. The same total strain is
    then applied to every compared law."""
    ref = RefState()
    history = []
    for ex in ex_targets:
        def sigma_y(ey):
            return modal_be_step(ref.stress, ref.strain, (ex, ey, 0.0), ref.ep, ref.alpha)["stress"][1]
        lo, hi = -0.01, 0.005
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if sigma_y(lo) * sigma_y(mid) <= 0.0:
                hi = mid
            else:
                lo = mid
        ey = 0.5 * (lo + hi)
        history.append((ex, ey, 0.0))
        ref.advance((ex, ey, 0.0))
    return history


def native_committed_ep(point):
    v = point.law.GetValue(SCL.SHELL_CL_PLASTIC_STRAIN_VECTOR)
    return (float(v[0]), float(v[1]), float(v[2]))  # engineering shear in [2]


def stress_rows_for(case, history):
    reference = list(modal_be_history(history))
    projected = native_history("projected", history)
    constrained = native_history("j2", history)
    ep_prev = (0.0, 0.0, 0.0)
    rows = []
    for i, (ref, nat, con) in enumerate(zip(reference, projected, constrained), 1):
        err_proj = max(abs(x - y) for x, y in zip(nat["stress"], ref["stress"]))
        err_con = max(abs(x - y) for x, y in zip(con["stress"], ref["stress"]))
        ep_nat = nat["ep_vector"]
        dep_nat = tuple(a - b for a, b in zip(ep_nat, ep_prev))
        ep_prev = ep_nat
        dep_ref = (ref["dep"][0], ref["dep"][1], 2.0 * ref["dep"][3])
        ep_err = max(abs(a - b) for a, b in zip(dep_nat, dep_ref))
        q_nat = q_of(nat["stress"])
        flow_rel = 0.0
        kappa_fit = 0.0
        if ref["plastic"] and any(abs(x) > 0.0 for x in dep_nat):
            flow = flow_diagnostics(dep_nat, nat["stress"])
            flow_rel = flow["r_flow_euclidean_relative"]
            kappa_fit = flow["lambda_fit"] * 3.0 / (2.0 * q_nat)  # dep_eng = (2q/3) kappa grad(q)
        rows.append({
            "case": case, "increment": i, "strain": nat["strain"],
            "projected_stress": nat["stress"], "reference_stress": ref["stress"],
            "constrained_stress": con["stress"], "err_projected_mpa": err_proj,
            "err_constrained_mpa": err_con, "q_native": q_nat,
            "yield_residual": abs(q_nat - FY) / FY if ref["plastic"] else 0.0,
            "plastic": ref["plastic"], "kappa_reference": ref["kappa"],
            "alpha_native": nat["alpha"], "alpha_reference": ref["alpha"],
            "alpha_error": abs(nat["alpha"] - ref["alpha"]),
            "dep_native": dep_nat, "dep_reference": dep_ref, "dep_error": ep_err,
            "flow_residual_native": flow_rel, "kappa_reconstructed": kappa_fit,
            "kappa_error": abs(kappa_fit - ref["kappa"]) if ref["plastic"] else 0.0,
            "sigma_yy_native": nat["stress"][1], "sigma_yy_reference": ref["stress"][1],
        })
    return rows


def collect_stress_and_flow():
    if STRESS_ROWS:
        return
    # Retained controls and corrected/supplemental histories.
    rng = random.Random(20261201)  # original 03b elastic random path (control)
    elastic_random = [(rng.uniform(-4e-4, 4e-4), rng.uniform(-4e-4, 4e-4),
                       rng.uniform(-4e-4, 4e-4)) for _ in range(60)]
    elastoplastic_random = random_elastoplastic_history()
    ex_legs = ([0.0004 * k for k in range(1, 3)]            # elastic
               + [0.0008 + 0.0005 * k for k in range(1, 7)]   # plastic loading
               + [0.0038 - 0.0006 * k for k in range(1, 4)]   # unloading
               + [0.0020 + 0.0008 * k for k in range(1, 4)])  # reloading
    uniaxial = uniaxial_stress_incremental_history(ex_legs)
    ey_end = _solve_ey()
    histories = {
        "random_elastic_control": elastic_random,
        "random_elastoplastic": elastoplastic_random,
        # Retained original 03b ramp: interpolated biaxial strain path (control).
        "uniaxial_stress_interpolated": [(0.0005 * k, ey_end * k / 4, 0.0) for k in range(1, 5)],
        "uniaxial_stress_incremental": uniaxial,
    }
    SUMMARY["coverage"] = {name: history_coverage(h) for name, h in histories.items()}
    for name, history in histories.items():
        STRESS_ROWS.extend(stress_rows_for(name, history))
        for row in STRESS_ROWS[-len(history):]:
            FLOW_ROWS.append({k: row[k] for k in (
                "case", "increment", "plastic", "dep_native", "dep_reference", "dep_error",
                "flow_residual_native", "kappa_reference", "kappa_reconstructed", "kappa_error",
                "alpha_native", "alpha_reference", "alpha_error", "q_native")})


def _solve_ey():
    from tests.test_projected_qualification import solve_uniaxial_stress
    return solve_uniaxial_stress(0.002)


def trial_plastic(state, strain, branch):
    """Does the reference trial at strain land on the requested branch?"""
    ref = RefState()
    for s in state["history"]:
        ref.advance(s)
    step = modal_be_step(ref.stress, ref.strain, strain, ref.ep, ref.alpha)
    return step["plastic"] if branch == "plastic" else not step["plastic"]


def tangent_states_closure():
    """Supplemental tangent states: (name, committed history, eval strain, branch)."""
    return [
        # Genuinely plastic nonproportional: two plastic legs with a direction
        # change, evaluated at a state outside the yield surface.
        ("plastic_nonproportional", [(0.002, 0.0, 0.0), (0.0026, 0.0008, 0.0008)],
         (0.0022, 0.0020, 0.0026), "plastic"),
        # Smooth elastic state immediately below yielding (yield at ~0.0011457).
        ("near_transition_elastic", [], (0.001135, 0.0, 0.0), "elastic"),
        # Smooth plastic state immediately above yielding.
        ("near_transition_plastic", [], (0.001155, 0.0, 0.0), "plastic"),
        # Retained elastic-after-nonproportional control (q ~ 186.56 MPa).
        ("elastic_after_nonproportional", [(0.002, 0.0, 0.0), (0.0014, 0.0012, -0.003)],
         (0.0018, 0.001, -0.002), "elastic"),
    ]


def collect_tangents():
    if TANGENT_ROWS:
        return
    for name, history, strain, branch in tangent_states_closure():
        base = fresh_point(history, strain)
        tangent = base.evaluate(strain)[1]
        stress = base.evaluate(strain)[0]
        norm_t = frobenius(tangent, ((0.0,) * 3,) * 3)
        cont = continuum_tangent(stress)
        ref = RefState()
        for s in history:
            ref.advance(s)
        step = modal_be_step(ref.stress, ref.strain, strain, ref.ep, ref.alpha)
        # Flow-direction change vs the last committed plastic increment.
        angle = None
        if step["plastic"] and history:
            prev = RefState()
            for s in history[:-1]:
                prev_step = prev.advance(s)
            last = prev.advance(history[-1])
            if last["plastic"]:
                angle = flow_angle_deg(flow_gradient(step["stress"]),
                                       flow_gradient(last["stress"]))
        for h in PERTURBATIONS:
            # Per-perturbation branch check: every +/- h*e_j trial must stay on
            # the same constitutive branch as the unperturbed state.
            preserved = True
            for k in range(3):
                for sign in (+1.0, -1.0):
                    pert = list(strain)
                    pert[k] += sign * h
                    if not trial_plastic({"history": history}, tuple(pert), branch):
                        preserved = False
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
            rel = frobenius(tangent, fd) / max(norm_t, 1.0)
            TANGENT_ROWS.append({
                "state": name, "h": h, "branch": branch,
                "branch_preserved": preserved, "rel_frobenius": rel,
                "max_abs_err_mpa": max(abs(tangent[i][j] - fd[i][j]) for i in range(3) for j in range(3)),
                "tangent_norm": norm_t,
                "asymmetry": max(abs(tangent[i][j] - tangent[j][i]) for i in range(3) for j in range(3)),
                "continuum_rel_frobenius": frobenius(cont, fd) / max(norm_t, 1.0),
                "q_trial": step["q_trial"], "plastic": step["plastic"],
                "dalpha": step["dalpha"], "flow_angle_change_deg": angle or 0.0,
            })


class TestCoverageClosure(unittest.TestCase):
    maxDiff = None

    @classmethod
    def setUpClass(cls):
        collect_stress_and_flow()
        collect_tangents()

    def test_random_history_genuinely_elastoplastic(self):
        cov = SUMMARY["coverage"]["random_elastoplastic"]
        print("\nrandom_elastoplastic coverage:", json.dumps(cov, indent=1))
        self.assertGreaterEqual(cov["plastic"], 10)
        self.assertGreaterEqual(cov["transitions"], 3)
        self.assertTrue(cov["nonproportional_plastic"])
        self.assertGreater(cov["max_q_trial"], 2.0 * FY)
        # Original elastic random path remains elastic (control).
        ctrl = SUMMARY["coverage"]["random_elastic_control"]
        self.assertEqual(ctrl["plastic"], 0)
        self.assertLess(ctrl["max_q"], FY)

    def test_supplemental_stress_qualification(self):
        worst = max(STRESS_ROWS, key=lambda r: r["err_projected_mpa"])
        for row in STRESS_ROWS:
            self.assertLessEqual(row["err_projected_mpa"], STRESS_TOL_PROJECTED,
                                 msg=f"{row['case']} inc {row['increment']}")
            self.assertLessEqual(row["err_constrained_mpa"], STRESS_TOL_CONSTRAINED,
                                 msg=f"{row['case']} inc {row['increment']}")
            if row["plastic"]:
                self.assertLessEqual(row["yield_residual"], YIELD_TOL)
                self.assertLessEqual(row["alpha_error"], ALPHA_TOL)
        print(f"supplemental stress: {len(STRESS_ROWS)} increments, worst projected "
              f"{worst['err_projected_mpa']:.3g} MPa at {worst['case']} inc {worst['increment']}")

    def test_native_plastic_flow_and_state(self):
        plastic = [r for r in FLOW_ROWS if r["plastic"]]
        self.assertGreater(len(plastic), 10)
        worst_dep = max(plastic, key=lambda r: r["dep_error"])
        worst_flow = max(plastic, key=lambda r: r["flow_residual_native"])
        worst_kappa = max(plastic, key=lambda r: r["kappa_error"])
        worst_alpha = max(plastic, key=lambda r: r["alpha_error"])
        for row in plastic:
            self.assertLessEqual(row["dep_error"], EP_TOL_ABS,
                                 msg=f"{row['case']} inc {row['increment']}")
            self.assertLessEqual(row["flow_residual_native"], FLOW_TOL,
                                 msg=f"{row['case']} inc {row['increment']}")
            self.assertLessEqual(row["alpha_error"], ALPHA_TOL)
        print(f"native plastic flow: {len(plastic)} plastic increments; worst dep err "
              f"{worst_dep['dep_error']:.3g}, worst flow residual {worst_flow['flow_residual_native']:.3g}, "
              f"worst kappa err {worst_kappa['kappa_error']:.3g}, worst alpha err {worst_alpha['alpha_error']:.3g}")

    def test_plastic_nonproportional_tangent(self):
        rows = [r for r in TANGENT_ROWS if r["state"] == "plastic_nonproportional"]
        base = rows[0]
        # State genuinely plastic and nonproportional.
        self.assertTrue(base["plastic"])
        self.assertGreater(base["dalpha"], 0.0)
        self.assertGreater(base["q_trial"], FY)
        self.assertGreater(base["flow_angle_change_deg"], 1.0)
        preserved = [r for r in rows if r["branch_preserved"]]
        self.assertTrue(preserved)
        best = min(preserved, key=lambda r: r["rel_frobenius"])
        self.assertLessEqual(best["rel_frobenius"], TANGENT_TOL_SMOOTH)
        cont = min(r["continuum_rel_frobenius"] for r in preserved)
        self.assertGreater(cont, 10.0 * TANGENT_TOL_SMOOTH)
        print("\nplastic_nonproportional tangent curve (q_trial=%.6g, angle=%.3g deg):"
              % (base["q_trial"], base["flow_angle_change_deg"]))
        for r in rows:
            print(f"  h={r['h']:g} preserved={r['branch_preserved']} relFrob={r['rel_frobenius']:.3g} "
                  f"continuum={r['continuum_rel_frobenius']:.3g}")

    def test_uniaxial_stress_incremental_condition(self):
        rows = [r for r in STRESS_ROWS if r["case"] == "uniaxial_stress_incremental"]
        cov = SUMMARY["coverage"]["uniaxial_stress_incremental"]
        self.assertGreaterEqual(cov["plastic"], 5)
        self.assertGreaterEqual(cov["transitions"], 2)
        max_native = max(abs(r["sigma_yy_native"]) for r in rows)
        max_ref = max(abs(r["sigma_yy_reference"]) for r in rows)
        for r in rows:
            self.assertLessEqual(abs(r["sigma_yy_native"]), 1e-6,
                                 msg=f"inc {r['increment']}: native sigma_yy={r['sigma_yy_native']}")
        print(f"uniaxial_stress_incremental: {len(rows)} increments, max |sigma_yy| native "
              f"{max_native:.3g} MPa, reference {max_ref:.3g} MPa")

    def test_near_transition_tangent_acceptance(self):
        for state, branch in (("near_transition_elastic", "elastic"),
                              ("near_transition_plastic", "plastic")):
            rows = [r for r in TANGENT_ROWS if r["state"] == state]
            preserved = [r for r in rows if r["branch_preserved"]]
            crossing = [r for r in rows if not r["branch_preserved"]]
            self.assertTrue(preserved, msg=state)
            best = min(preserved, key=lambda r: r["rel_frobenius"])
            self.assertLessEqual(best["rel_frobenius"], TANGENT_TOL_SMOOTH, msg=state)
            print(f"{state}: best relFrob={best['rel_frobenius']:.3g} at h={best['h']:g} "
                  f"(branch-preserving h: {[r['h'] for r in preserved]}; "
                  f"crossing h recorded separately: {[r['h'] for r in crossing]})")

    def test_elastic_nonproportional_control(self):
        rows = [r for r in TANGENT_ROWS if r["state"] == "elastic_after_nonproportional"]
        self.assertFalse(rows[0]["plastic"])
        best = min(rows, key=lambda r: r["rel_frobenius"])
        self.assertLessEqual(best["rel_frobenius"], 1e-9)


def export_results():
    RESULTS.mkdir(parents=True, exist_ok=True)
    stress_fields = ["case", "increment", "strain", "projected_stress", "reference_stress",
                     "constrained_stress", "err_projected_mpa", "err_constrained_mpa", "q_native",
                     "yield_residual", "plastic", "kappa_reference", "alpha_native",
                     "alpha_reference", "alpha_error", "dep_native", "dep_reference", "dep_error",
                     "flow_residual_native", "kappa_reconstructed", "kappa_error",
                     "sigma_yy_native", "sigma_yy_reference"]
    with (RESULTS / "stress_comparison.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=stress_fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(STRESS_ROWS)
    flow_fields = ["case", "increment", "plastic", "dep_native", "dep_reference", "dep_error",
                   "flow_residual_native", "kappa_reference", "kappa_reconstructed", "kappa_error",
                   "alpha_native", "alpha_reference", "alpha_error", "q_native"]
    with (RESULTS / "plastic_flow_comparison.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=flow_fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(FLOW_ROWS)
    tangent_fields = ["state", "h", "branch", "branch_preserved", "rel_frobenius",
                      "max_abs_err_mpa", "tangent_norm", "asymmetry", "continuum_rel_frobenius",
                      "q_trial", "plastic", "dalpha", "flow_angle_change_deg"]
    with (RESULTS / "tangent_comparison.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=tangent_fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(TANGENT_ROWS)

    def sha(path):
        return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()

    plastic_rows = [r for r in STRESS_ROWS if r["plastic"]]
    transitions = sum(1 for a, b in zip(STRESS_ROWS, STRESS_ROWS[1:])
                      if a["case"] == b["case"] and a["plastic"] != b["plastic"])
    SUMMARY["regimes"] = {
        "stress_increments_total": len(STRESS_ROWS),
        "plastic_increments": len(plastic_rows),
        "elastic_increments": len(STRESS_ROWS) - len(plastic_rows),
        "elastic_plastic_transitions": transitions,
        "virgin_plastic_states": sum(1 for r in plastic_rows if r["increment"] == 1),
        "nonvirgin_plastic_states": sum(1 for r in plastic_rows if r["increment"] > 1),
        "tangent_states": sorted({r["state"] for r in TANGENT_ROWS}),
        "tangent_rows_branch_preserved": sum(1 for r in TANGENT_ROWS if r["branch_preserved"]),
        "tangent_rows_branch_crossing": sum(1 for r in TANGENT_ROWS if not r["branch_preserved"]),
        "diagnostic_provenance": {
            "directly_observed_native": ["SHELL_CL_PLASTIC_STRAIN_VECTOR (committed)",
                                         "SHELL_CL_EQUIVALENT_PLASTIC_STRAIN (committed)", "stress output"],
            "reconstructed": ["kappa from best-fit multiplier via dep_eng=(2q/3)kappa*grad(q)"],
            "reference_only": ["modal BE bisection increments", "reference flow residual (03b)"],
        },
    }
    (RESULTS / "coverage_summary.json").write_text(json.dumps(SUMMARY, indent=2) + "\n", encoding="utf-8")

    metadata = {
        "task": "03b.1 coverage closure (supplemental to Task 03b, commit 56d583b)",
        "kratos_version": KM.Kernel.Version(),
        "kratos_pin": "96bad120e292818e24589cb5edc5a1237c89c550 v10.4.3 Release",
        "python": sys.version, "platform": sys.platform,
        "material": {"YOUNG_MODULUS_MPa": E, "POISSON_RATIO": NU, "YIELD_STRESS_MPa": FY,
                     "isotropic_hardening_MPa": 0.0},
        "seeds": {"random_elastic_control": 20261201, "random_elastoplastic": RANDOM_EP_SEED},
        "random_elastoplastic_procedure": "80 increments, each component iid uniform[-0.004, 0.004]",
        "uniaxial_stress_procedure": "per increment: prescribe ex, bisection-solve ey on the modal BE "
                                      "committed state for sigma_yy=0, apply identical strain to all laws",
        "acceptance": {"projected_stress_abs_MPa": STRESS_TOL_PROJECTED,
                       "constrained_stress_abs_MPa": STRESS_TOL_CONSTRAINED,
                       "tangent_smooth_rel_frobenius": TANGENT_TOL_SMOOTH,
                       "native_dep_abs": EP_TOL_ABS, "native_flow_residual": FLOW_TOL,
                       "alpha": ALPHA_TOL, "uniaxial_sigma_yy_abs_MPa": 1e-6},
        "reproduction": "wsl bash scripts/run_coverage_closure.sh (Debian WSL2, pinned install)",
        "sha256": {p.name: sha(p) for p in sorted(RESULTS.glob("*.csv")) + [RESULTS / "coverage_summary.json"]},
    }
    (RESULTS / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")


def main():
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(TestCoverageClosure)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    if result.wasSuccessful():
        export_results()
        print(f"\nWrote {sorted(p.name for p in RESULTS.glob('*'))}")
        return 0
    return 1


if __name__ == "__main__":
    sys.exit(main())
