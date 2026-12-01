"""Task 04 — scientific qualification of the three-component plane-stress J2 law.

Native campaign against independent Python references
(verification.scientific_reference): large-scale virgin-state verification,
incremental-history verification, Newton initialization campaign (zero vs
analytical lower bound, Python reference with identical tolerance; the native
law's lower-bound start is code-inspected and its iteration count is not
exposed), rotational covariance, the archived S235 literature counterexample,
and the second van 't Hof et al. (2023) verification-path counterexample
(E=210000 MPa, nu=0.3, fy=400 MPa, ey=-0.5 ex, gamma_xy=0) at 40/400/4000
increments per 1% axial strain.

N, mm, MPa; engineering shear. Run in the pinned WSL2 environment via
scripts/run_scientific_qualification.sh. Writes results/scientific_qualification/.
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
import KratosMultiphysics.ShellConstitutiveLawsApplication as SCL

from tests.common import MaterialPoint, E, NU, FY
from verification.stock_replay import equivalent as q_of, gradient as flow_gradient, flow_diagnostics
from verification import scientific_reference as sr

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results" / "scientific_qualification"

# Established acceptance targets (docs/VERIFICATION_PLAN.md); not weakened.
STRESS_TOL_PROJECTED = 1e-4      # MPa, native projected vs exact discrete BE
STRESS_TOL_CONSTRAINED = 5e-3     # MPa, constrained 3D reference comparison
YIELD_TOL = 1e-8                  # |q-fy|/fy on regular plastic steps
FLOW_TOL = 1e-8                   # relative plastic-flow direction residual
ALPHA_TOL = 1e-10                 # equivalent plastic strain agreement
COVARIANCE_TOL = 1e-9             # relative rotational covariance

SEED_VIRGIN = 20260903            # companion base seed (documented in plan rev 7)
SEED_PATHS = 20260904
SEED_NEWTON = 20260905
VIRGIN_STATES = 20000
VIRGIN_SD = 0.004
N_PATHS = 200
PATH_INCREMENTS = 50
PATH_SD = 2e-4
REFINEMENTS = (40, 400, 4000)    # increments per 1% axial strain
EX_POINTS = (0.005, 0.010, 0.020)

# Second counterexample material (van 't Hof et al. 2023 verification path).
E2, NU2, FY2 = 210000.0, 0.3, 400.0

VIRGIN_ROWS = []
PATH_ROWS = []
NEWTON_ROWS = []
NEWTON_PAIRED_ROWS = []
COVARIANCE_ROWS = []
LIT_PATH_ROWS = []
LIT_REFINEMENT_ROWS = []
LIT_CURVE_ROWS = []
S235_ROWS = []
SUMMARY = {}


def make_point(E_, nu_, fy_):
    """Native projected-law material point with explicit material constants."""
    model = KM.Model()
    mp = model.CreateModelPart("MP")
    mp.ProcessInfo.SetValue(KM.DOMAIN_SIZE, 3)
    mp.ProcessInfo.SetValue(KM.STEP, 1)
    props = mp.CreateNewProperties(1)
    props.SetValue(KM.YOUNG_MODULUS, E_)
    props.SetValue(KM.POISSON_RATIO, nu_)
    props.SetValue(KM.DENSITY, 0.0)
    props.SetValue(KM.YIELD_STRESS, fy_)
    props.SetValue(KM.THICKNESS, 1.0)
    props.SetValue(KM.CONSTITUTIVE_LAW, SCL.PlaneStressJ2ProjectedLaw())
    for i, xyz in enumerate(((0., 0., 0.), (1., 0., 0.), (0., 1., 0.)), 1):
        mp.CreateNewNode(i, *xyz)
    element = mp.CreateNewElement("ShellThinElement3D3N", 1, [1, 2, 3], props)
    geometry = element.GetGeometry()
    shape = KM.Vector(3)
    for i in range(3):
        shape[i] = 1.0 / 3.0
    law = props.GetValue(KM.CONSTITUTIVE_LAW).Clone()
    law.InitializeMaterial(props, geometry, shape)
    law.Check(props, geometry, mp.ProcessInfo)
    params = KM.ConstitutiveLawParameters(geometry, props, mp.ProcessInfo)
    strain, stress, tangent = KM.Vector(3), KM.Vector(3), KM.Matrix(3, 3)
    params.SetStrainVector(strain)
    params.SetStressVector(stress)
    params.SetConstitutiveMatrix(tangent)
    params.SetShapeFunctionsValues(shape)
    options = KM.Flags()
    for flag in (KM.ConstitutiveLaw.USE_ELEMENT_PROVIDED_STRAIN,
                 KM.ConstitutiveLaw.COMPUTE_STRESS,
                 KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR):
        options.Set(flag, True)
    params.SetOptions(options)

    class _Point:
        pass
    p = _Point()
    # Keep every Kratos object alive for the lifetime of the point: the law
    # holds references into geometry/props, and GC of the model would segfault.
    p.model, p.mp, p.props, p.element, p.geometry, p.shape = model, mp, props, element, geometry, shape
    p.law, p.params, p.strain, p.stress, p.tangent = law, params, strain, stress, tangent

    def evaluate(s, commit=False):
        for i, v in enumerate(s):
            strain[i] = float(v)
        law.CalculateMaterialResponsePK2(params)
        out = tuple(float(stress[i]) for i in range(3))
        if commit:
            law.FinalizeMaterialResponsePK2(params)
        return out
    def evaluate_tt(s):
        """Trial evaluation returning (stress, 3x3 tangent); same options."""
        for i, v in enumerate(s):
            strain[i] = float(v)
        law.CalculateMaterialResponsePK2(params)
        out = tuple(float(stress[i]) for i in range(3))
        tt = tuple(tuple(float(tangent[i, j]) for j in range(3)) for i in range(3))
        return out, tt

    p.evaluate = evaluate
    p.evaluate_tt = evaluate_tt
    p.alpha = lambda: float(law.GetValue(SCL.SHELL_CL_EQUIVALENT_PLASTIC_STRAIN))
    p.ep_vector = lambda: tuple(float(law.GetValue(SCL.SHELL_CL_PLASTIC_STRAIN_VECTOR)[i]) for i in range(3))
    def ep_tensor():
        # KM.PLASTIC_STRAIN_TENSOR is not exposed to Python; reconstruct the
        # symmetric 3x3 tensor from the engineering vector and the law-enforced
        # plastic incompressibility ep_zz = -(ep_xx + ep_yy) (checked by the law
        # to 1e-11 in Integrate).
        v = p.ep_vector()
        zz = -(v[0] + v[1])
        return ((v[0], 0.5 * v[2], 0.0), (0.5 * v[2], v[1], 0.0), (0.0, 0.0, zz))

    p.ep_tensor = ep_tensor
    return p


def collect_s235():
    """First literature counterexample (S235 single step, fy=235)."""
    if S235_ROWS:
        return
    strain = (0.002, 0.0, 0.0)
    be = next(iter(sr.modal_be_history([strain], E, NU, FY)))
    con3d = next(iter(sr.constrained_3d_history([strain], E, NU, FY)))
    r39 = next(iter(sr.route39_history([strain], E, NU, FY)))
    native_point = make_point(E, NU, FY)
    native = native_point.evaluate(strain)
    methods = [
        ("route39_reconstructed", r39["stress"], "reconstructed direct algebraic Eq. (39): sigma=(fy/q_trial) sigma_trial"),
        ("route41_archived", sr.ARCHIVED_S235_ROUTE41, "archived published Eq. (41) values (docs/s235_reference_output.txt), not reconstructed"),
        ("modal_be_reference", be["stress"], "independent Python modal BE bisection"),
        ("constrained_3d_reference", con3d["stress"], "independent constrained 3D radial return"),
        ("native_projected", native, "native PlaneStressJ2ProjectedLaw"),
    ]
    for name, stress, prov in methods:
        S235_ROWS.append({
            "method": name, "sigma_x": stress[0], "sigma_y": stress[1], "tau_xy": stress[2],
            "q": q_of(stress), "delta_vs_modal_be_mpa": max(abs(x - y) for x, y in zip(stress, be["stress"])),
            "provenance": prov,
        })


def collect_virgin():
    """20,000 seeded virgin states: one reused native point, trial-only
    evaluations from the committed virgin state; reference modal BE per state.
    Task 05 correction (Sec 3.2): the independent constrained 3D reference is
    now evaluated on every one of the 20,000 archived deterministic states
    (previously a 1-in-25 subset), reusing the exact archived inputs."""
    if VIRGIN_ROWS:
        return
    rng = random.Random(SEED_VIRGIN)
    point = make_point(E, NU, FY)
    worst = 0.0
    n_plastic = 0
    con3d_checked = 0
    con3d_worst = 0.0
    for i in range(VIRGIN_STATES):
        strain = (rng.gauss(0.0, VIRGIN_SD), rng.gauss(0.0, VIRGIN_SD), rng.gauss(0.0, VIRGIN_SD))
        ref = next(iter(sr.modal_be_history([strain], E, NU, FY)))
        native = point.evaluate(strain)  # trial only; committed state stays virgin
        err = max(abs(x - y) for x, y in zip(native, ref["stress"]))
        worst = max(worst, err)
        n_plastic += int(ref["plastic"])
        yield_res = abs(q_of(native) - FY) / FY if ref["plastic"] else 0.0
        # Full-coverage constrained 3D comparison on the exact same input state.
        con3d = next(iter(sr.constrained_3d_history([strain], E, NU, FY)))
        con3d_err = max(abs(x - y) for x, y in zip(native, con3d["stress"]))
        con3d_worst = max(con3d_worst, con3d_err)
        con3d_checked += 1
        VIRGIN_ROWS.append({
            "index": i, "strain": strain, "plastic": ref["plastic"],
            "native_stress": native, "reference_stress": ref["stress"],
            "err_mpa": err, "q_native": q_of(native), "yield_residual": yield_res,
            "constrained3d_err_mpa": con3d_err,
        })
        if point.alpha() != 0.0:
            raise RuntimeError("virgin campaign: committed state was modified by a trial")
    SUMMARY["virgin"] = {
        "states": VIRGIN_STATES, "seed": SEED_VIRGIN, "strain_sd": VIRGIN_SD,
        "plastic": n_plastic, "elastic": VIRGIN_STATES - n_plastic,
        "worst_err_mpa": worst, "constrained3d_comparisons": con3d_checked,
        "constrained3d_coverage": "full campaign (all 20000 archived states)",
        "constrained3d_worst_err_mpa": con3d_worst,
    }


def collect_paths():
    """Seeded incremental paths, committed on one native point per path;
    reference modal BE; yield/alpha residuals per increment. Family A uses the
    documented companion setting (200 paths x 50 increments, SD 2e-4); family B
    adds deeper-plastic random walks (100 paths x 50 increments, SD 1e-3) so the
    campaign covers both regimes densely."""
    if PATH_ROWS:
        return
    rng = random.Random(SEED_PATHS)
    worst = 0.0
    worst_yield = 0.0
    worst_alpha = 0.0
    n_plastic = 0
    con3d_checked = 0
    con3d_worst = 0.0
    families = (("A", N_PATHS, PATH_SD), ("B", N_PATHS // 2, 5.0 * PATH_SD))
    for family, n_paths, sd in families:
        for p in range(n_paths):
            history = [(rng.gauss(0.0, sd), rng.gauss(0.0, sd), rng.gauss(0.0, sd))
                       for _ in range(PATH_INCREMENTS)]
            # Total-strain path: accumulate to absolute strains.
            acc = (0.0, 0.0, 0.0)
            total = []
            for de in history:
                acc = tuple(a + b for a, b in zip(acc, de))
                total.append(acc)
            point = make_point(E, NU, FY)
            # Task 05 correction (Sec 3.2): constrained 3D reference over the full
            # incremental history of every path (exact archived inputs reused).
            con3d_steps = list(sr.constrained_3d_history(total, E, NU, FY))
            for i, (strain, ref, con3d) in enumerate(
                    zip(total, sr.modal_be_history(total, E, NU, FY), con3d_steps), 1):
                native = point.evaluate(strain, commit=True)
                err = max(abs(x - y) for x, y in zip(native, ref["stress"]))
                worst = max(worst, err)
                yres = abs(q_of(native) - FY) / FY if ref["plastic"] else 0.0
                ares = abs(point.alpha() - ref["alpha"])
                worst_yield = max(worst_yield, yres)
                worst_alpha = max(worst_alpha, ares)
                n_plastic += int(ref["plastic"])
                con3d_err = max(abs(x - y) for x, y in zip(native, con3d["stress"]))
                con3d_worst = max(con3d_worst, con3d_err)
                con3d_checked += 1
                PATH_ROWS.append({
                    "family": family, "path": p, "increment": i, "strain": strain,
                    "plastic": ref["plastic"],
                    "native_stress": native, "reference_stress": ref["stress"], "err_mpa": err,
                    "constrained3d_err_mpa": con3d_err,
                    "q_native": q_of(native), "yield_residual": yres,
                    "alpha_native": point.alpha(), "alpha_reference": ref["alpha"],
                    "alpha_error": ares, "kappa_reference": ref["kappa"],
                })
    SUMMARY["incremental"] = {
        "families": {f: {"paths": n, "increment_sd": sd} for f, n, sd in families},
        "seed": SEED_PATHS,
        "plastic_increments": n_plastic,
        "total_increments": len(PATH_ROWS), "worst_err_mpa": worst,
        "worst_yield_residual": worst_yield, "worst_alpha_error": worst_alpha,
        "constrained3d_comparisons": con3d_checked,
        "constrained3d_coverage": "full campaign (all 15000 archived increments)",
        "constrained3d_worst_err_mpa": con3d_worst,
    }


def collect_newton():
    """Paired zero- vs lower-bound-start Newton campaign (Python reference,
    identical residual tolerance 1e-12 relative, identical maximum iteration
    limit, identical residual definition, and -- corrected in Task 05 --
    exactly the same trial states for both initialization strategies; per-trial
    paired iteration counts and differences are recorded in NEWTON_PAIRED_ROWS).
    The native law uses the lower-bound start (code-inspected) with max 16
    iterations; its public interface does not expose iteration counts, so all
    counts here are numerical replica measurements, not observed native
    iteration counts."""
    if NEWTON_ROWS:
        return
    # Companion-scale campaign at the agreed steel parameters (paired samples).
    steel = sr.newton_campaign(SEED_NEWTON, 50000, E, NU, FY)
    for start, st in steel["stats"].items():
        NEWTON_ROWS.append({"config": "E=210000,nu=0.3,fy=235,n=50000", "seed": SEED_NEWTON,
                            "start": start, **st})
    NEWTON_PAIRED_ROWS.extend(steel["paired"])
    # Material-range sweep: admissible perfect-plastic range E>0, -1<nu<0.5, fy>0.
    for nu in (-0.9, -0.5, 0.0, 0.3, 0.49):
        for fy in (100.0, 235.0, 400.0, 1000.0):
            camp = sr.newton_campaign(SEED_NEWTON + int(round((nu + 1) * 100)) * 7 + int(fy), 5000, E, nu, fy)
            for start, st in camp["stats"].items():
                NEWTON_ROWS.append({"config": f"E=210000,nu={nu},fy={fy},n=5000",
                                    "seed": SEED_NEWTON, "start": start, **st})
    # Special modal states at steel parameters: pure mean, pure deviatoric,
    # near-elastic, large trial. Lower bound is exact for zero mean mode.
    specials = {
        "pure_mean": (400.0, 400.0, 0.0),
        "pure_deviatoric": (300.0, -300.0, 0.0),
        "pure_shear": (0.0, 0.0, 200.0),
        "near_elastic": (235.0 * (1.0 + 1e-9), 0.0, 0.0),
        "large_trial": (5000.0, -2000.0, 1500.0),
    }
    for name, trial in specials.items():
        row = {"config": f"special:{name}", "seed": None}
        for start in ("zero", "lower"):
            res = sr.newton_solve(trial, E, NU, FY, start=start)
            row[start + "_iterations"] = res["iterations"]
            row[start + "_converged"] = res["converged"]
            row[start + "_in_bracket"] = res["in_bracket"]
            row[start + "_kappa"] = res["kappa"]
        NEWTON_ROWS.append(row)
    agg = {}
    for start in ("zero", "lower"):
        rows = [r for r in NEWTON_ROWS if r.get("start") == start and "max_iterations" in r]
        agg[start] = {
            "configs": len(rows),
            "total_failures": sum(r["failures"] for r in rows),
            "total_bracket_violations": sum(r["bracket_violations"] for r in rows),
            "max_iterations_overall": max(r["max_iterations"] for r in rows),
            "max_mean_iterations": max(r["mean_iterations"] for r in rows),
        }
    diffs = [r["iterations_lower_minus_zero"] for r in NEWTON_PAIRED_ROWS]
    agg["paired"] = {
        "config": "E=210000,nu=0.3,fy=235,n=50000 (identical trials for both starts)",
        "plastic_trials": len(NEWTON_PAIRED_ROWS),
        "mean_lower_minus_zero": sum(diffs) / len(diffs) if diffs else 0.0,
        "max_lower_minus_zero": max(diffs) if diffs else 0,
        "min_lower_minus_zero": min(diffs) if diffs else 0,
        "cases_lower_worse_than_zero": sum(1 for d in diffs if d > 0),
        "cases_equal": sum(1 for d in diffs if d == 0),
        "zero_failures": sum(0 if r["zero_converged"] else 1 for r in NEWTON_PAIRED_ROWS),
        "lower_failures": sum(0 if r["lower_converged"] else 1 for r in NEWTON_PAIRED_ROWS),
        "note": "numerical replica measurements of the reference Newton with identical inputs; "
                "not directly observed native iteration counts",
    }
    SUMMARY["newton"] = agg


def collect_covariance():
    """Rotational covariance: response(R*eps) == R*response(eps) with the
    committed history rotated identically, virgin and preloaded, elastic and
    plastic. Task 05 correction (Sec 3.3): diagnostics extended to the committed
    plastic strain tensor (full 3x3, rotated as R T R^T), the equivalent
    plastic strain (scalar invariant), and the analytical algorithmic tangent,
    using the correct engineering-strain and tensorial-stress transformation
    operators R_e, R_s (R_s^T R_e = I, neither orthogonal); the tangent
    transforms as C' = R_s C R_s^T, derived from the stress/strain operators.
    Small-strain material-frame covariance only, not finite-rotation shell
    objectivity."""
    if COVARIANCE_ROWS:
        return
    histories = {
        "virgin_elastic": ([], (0.0005, -0.0002, 0.0003)),
        "virgin_plastic": ([], (0.002, 0.0005, 0.0008)),
        "preloaded_plastic": ([(0.002, 0.0, 0.0), (0.0026, 0.0008, 0.0008)], (0.0022, 0.0020, 0.0026)),
        "preloaded_elastic": ([(0.002, 0.0, 0.0), (0.0014, 0.0012, -0.003)], (0.0018, 0.001, -0.002)),
    }
    worst = 0.0
    worst_ep = 0.0
    worst_ep_tensor = 0.0
    worst_alpha = 0.0
    worst_tangent = 0.0
    # Verify the operator identity R_s^T R_e = I numerically (work conjugacy).
    conjugacy_dev = 0.0
    for theta_deg in (17.0, 45.0, 133.0, 262.5):
        R_e, R_s = sr.rotation_matrices(math.radians(theta_deg))
        prod = sr.mat_mul(sr.mat_transpose(R_s), R_e)
        for i in range(3):
            for j in range(3):
                conjugacy_dev = max(conjugacy_dev, abs(prod[i][j] - (1.0 if i == j else 0.0)))
    for name, (hist, strain) in histories.items():
        base = make_point(E, NU, FY)
        for s in hist:
            base.evaluate(s, commit=True)
        sigma, tangent = base.evaluate_tt(strain)
        ep_vec = base.ep_vector()
        ep_ten = base.ep_tensor()
        alpha = base.alpha()
        for theta_deg in (0.0, 17.0, 45.0, 90.0, 133.0, 180.0, 262.5):
            theta = math.radians(theta_deg)
            rot = make_point(E, NU, FY)
            for s in hist:
                rot.evaluate(sr.rotate_voigt(s, theta), commit=True)
            sigma_rot, tangent_rot = rot.evaluate_tt(sr.rotate_voigt(strain, theta))
            expect = sr.rotate_stress(sigma, theta)
            diff = max(abs(x - y) for x, y in zip(sigma_rot, expect))
            scale = max(1.0, max(abs(x) for x in expect))
            rel = diff / scale
            worst = max(worst, rel)
            # Committed plastic strain vector (engineering Voigt) and tensor.
            ep_rot = rot.ep_vector()
            ep_expect = sr.rotate_voigt(ep_vec, theta)
            ep_diff = max(abs(x - y) for x, y in zip(ep_rot, ep_expect))
            ep_scale = max(1.0, max(abs(x) for x in ep_expect))
            ep_rel = ep_diff / ep_scale
            worst_ep = max(worst_ep, ep_rel)
            ep_ten_rot = rot.ep_tensor()
            ep_ten_expect = sr.rotate_tensor3(ep_ten, theta)
            ep_ten_diff = max(abs(ep_ten_rot[i][j] - ep_ten_expect[i][j])
                              for i in range(3) for j in range(3))
            ep_ten_scale = max(1.0, max(abs(ep_ten[i][j]) for i in range(3) for j in range(3)))
            ep_ten_rel = ep_ten_diff / ep_ten_scale
            worst_ep_tensor = max(worst_ep_tensor, ep_ten_rel)
            # Equivalent plastic strain: scalar invariant.
            alpha_rot = rot.alpha()
            alpha_rel = abs(alpha_rot - alpha) / max(1.0, abs(alpha))
            worst_alpha = max(worst_alpha, alpha_rel)
            # Algorithmic tangent: C' = R_s C R_s^T (derived, not assumed orthogonal).
            tangent_expect = sr.rotate_tangent(tangent, theta)
            tan_diff = max(abs(tangent_rot[i][j] - tangent_expect[i][j])
                           for i in range(3) for j in range(3))
            tan_scale = max(1.0, max(abs(tangent[i][j]) for i in range(3) for j in range(3)))
            tan_rel = tan_diff / tan_scale
            worst_tangent = max(worst_tangent, tan_rel)
            COVARIANCE_ROWS.append({"case": name, "theta_deg": theta_deg,
                                    "sigma_base": sigma, "sigma_rotated_native": sigma_rot,
                                    "sigma_rotated_expected": expect,
                                    "abs_diff_mpa": diff, "rel_diff": rel,
                                    "ep_vector_base": ep_vec, "ep_vector_rotated_native": ep_rot,
                                    "ep_vector_rotated_expected": ep_expect, "ep_rel_diff": ep_rel,
                                    "ep_tensor_base": ep_ten, "ep_tensor_rotated_native": ep_ten_rot,
                                    "ep_tensor_rotated_expected": ep_ten_expect,
                                    "ep_tensor_rel_diff": ep_ten_rel,
                                    "alpha_base": alpha, "alpha_rotated_native": alpha_rot,
                                    "alpha_rel_diff": alpha_rel,
                                    "tangent_base": tangent, "tangent_rotated_native": tangent_rot,
                                    "tangent_rotated_expected": tangent_expect,
                                    "tangent_rel_diff": tan_rel})
    SUMMARY["covariance"] = {"cases": len(histories), "angles": 7, "worst_rel_diff": worst,
                             "worst_ep_vector_rel_diff": worst_ep,
                             "worst_ep_tensor_rel_diff": worst_ep_tensor,
                             "worst_alpha_rel_diff": worst_alpha,
                             "worst_tangent_rel_diff": worst_tangent,
                             "conjugacy_max_deviation_RsTRe_I": conjugacy_dev,
                             "tangent_transform": "C' = R_s C R_s^T with R_e = R_s^{-T} (engineering-Voigt, non-orthogonal)",
                             "scope": "small-strain material-frame covariance, not finite-rotation shell objectivity"}


def collect_literature_path():
    """Second van 't Hof et al. (2023) counterexample: ey = -0.5 ex, gamma = 0,
    fy = 400 MPa, virgin. Four methods x refinement levels; evaluation at first
    yield and ex = 0.005/0.010/0.020."""
    if LIT_PATH_ROWS:
        return
    ex_y, sig_y = sr.first_yield_state(E2, NU2, FY2)
    SUMMARY["second_counterexample"] = {
        "E": E2, "nu": NU2, "fy": FY2, "path": "ey=-0.5 ex, gamma_xy=0",
        "first_yield_ex": ex_y, "first_yield_stress": sig_y,
    }
    # Analytic first-yield row (all methods start on the elastic ray there).
    # Task 05 correction (Sec 3.4): no zero placeholders -- yield_residual is the
    # actually computed signed (q-fy)/fy (zero here only because q=fy by
    # construction), and flow_residual is NA because no plastic increment exists.
    for method in ("native_projected", "modal_be_reference", "constrained_3d_reference", "route39_reconstructed"):
        LIT_PATH_ROWS.append({"refinement": 0, "method": method, "eval_point": "first_yield",
                              "ex": ex_y, "sigma_x": sig_y[0], "sigma_y": sig_y[1], "tau_xy": 0.0,
                              "q": q_of(sig_y), "yield_residual": (q_of(sig_y) - FY2) / FY2,
                              "flow_residual": "NA", "flow_residual_basis": "NA_analytic_elastic_direction",
                              "delta_vs_modal_be_mpa": 0.0, "provenance": "analytic elastic direction (1-nu/2, nu-1/2, 0) normalized to q=fy"})
    fine = REFINEMENTS[-1]
    for level in REFINEMENTS:
        path = sr.second_counterexample_path(0.02, level)
        native_point = make_point(E2, NU2, FY2)
        native_steps = []
        for strain in path:
            native_point.evaluate(strain, commit=True)
            native_steps.append({"strain": strain, "stress": native_point.evaluate(strain),
                                 "ep": native_point.ep_vector()})
        be_steps = list(sr.modal_be_history(path, E2, NU2, FY2))
        con_steps = list(sr.constrained_3d_history(path, E2, NU2, FY2))
        r39_steps = list(sr.route39_history(path, E2, NU2, FY2))
        # Route (39) is a stress-only reconstruction: recompute its elastic trial
        # per step so its plastic increment can be INFERRED through the elastic
        # compliance (clearly distinguished from an internal plastic variable).
        r39_trials = []
        prev_stress = (0.0, 0.0, 0.0)
        prev_strain = (0.0, 0.0, 0.0)
        for st in r39_steps:
            de = tuple(a - b for a, b in zip(st["strain"], prev_strain))
            trial = tuple(s + e for s, e in zip(prev_stress, sr.ps_elastic(de, E2, NU2)))
            r39_trials.append(trial)
            prev_stress = st["stress"]
            prev_strain = st["strain"]
        # Full curve at the finest level for plotting.
        if level == fine:
            for i in range(len(path)):
                for method, steps in (("native_projected", native_steps), ("modal_be_reference", be_steps),
                                      ("constrained_3d_reference", con_steps), ("route39_reconstructed", r39_steps)):
                    st = steps[i]
                    LIT_CURVE_ROWS.append({"refinement": level, "method": method, "increment": i + 1,
                                           "ex": st["strain"][0], "ey": st["strain"][1],
                                           "sigma_x": st["stress"][0], "sigma_y": st["stress"][1],
                                           "tau_xy": st["stress"][2], "q": q_of(st["stress"])})
        # Evaluation points: first plastic increment and the nearest increments
        # to each ex target.
        eval_idx = {"first_yield": next(i for i, s in enumerate(be_steps) if s["plastic"])}
        for target in EX_POINTS:
            eval_idx[f"ex={target}"] = min(range(len(path)), key=lambda i: abs(path[i][0] - target))
        for point_name, i in eval_idx.items():
            rows = {}
            rows["native_projected"] = native_steps[i]["stress"]
            rows["modal_be_reference"] = be_steps[i]["stress"]
            rows["constrained_3d_reference"] = con_steps[i]["stress"]
            rows["route39_reconstructed"] = r39_steps[i]["stress"]
            be_stress = be_steps[i]["stress"]
            # Task 05 correction (Sec 3.4): actual flow residuals wherever an
            # update and flow increment are defined; explicit NA otherwise; no
            # zero placeholders. Plastic increments: native and both references
            # carry internal plastic variables; route (39) is stress-only, so its
            # increment is inferred through the elastic compliance and labelled.
            plastic = be_steps[i]["plastic"]
            deps = {}
            if plastic:
                prev_ep = native_steps[i - 1]["ep"] if i > 0 else (0.0, 0.0, 0.0)
                deps["native_projected"] = (
                    tuple(a - b for a, b in zip(native_steps[i]["ep"], prev_ep)),
                    "internal_plastic_variable")
                dep_be = be_steps[i]["dep"]  # (xx, yy, zz, xy) tensorial
                deps["modal_be_reference"] = ((dep_be[0], dep_be[1], 2.0 * dep_be[3]),
                                              "internal_plastic_variable")
                prev_ep6 = con_steps[i - 1]["ep"] if i > 0 else (0.0,) * 6
                dep_con = tuple(a - b for a, b in zip(con_steps[i]["ep"], prev_ep6))
                deps["constrained_3d_reference"] = ((dep_con[0], dep_con[1], 2.0 * dep_con[3]),
                                                     "internal_plastic_variable")
                deps["route39_reconstructed"] = (
                    sr.infer_dep_elastic_compliance(r39_trials[i], r39_steps[i]["stress"], E2, NU2),
                    "inferred_elastic_compliance_no_internal_variable")
            for method, stress in rows.items():
                q = q_of(stress)
                # Signed, actually computed yield residual for every row (elastic
                # rows are negative; no zero placeholder for uncomputed values).
                yres = (q - FY2) / FY2
                if plastic and method in deps:
                    dep, basis = deps[method]
                    fres = flow_diagnostics(dep, stress)["r_flow_euclidean_relative"] if any(
                        abs(x) > 0.0 for x in dep) else 0.0
                    fbasis = basis
                else:
                    fres = "NA"
                    fbasis = "NA_elastic_step" if not plastic else "NA"
                LIT_PATH_ROWS.append({
                    "refinement": level, "method": method, "eval_point": point_name,
                    "ex": path[i][0], "sigma_x": stress[0], "sigma_y": stress[1], "tau_xy": stress[2],
                    "q": q, "yield_residual": yres, "flow_residual": fres, "flow_residual_basis": fbasis,
                    "delta_vs_modal_be_mpa": max(abs(x - y) for x, y in zip(stress, be_stress)),
                    "provenance": {"native_projected": "native PlaneStressJ2ProjectedLaw",
                                   "modal_be_reference": "Python modal BE bisection",
                                   "constrained_3d_reference": "Python constrained 3D radial return",
                                   "route39_reconstructed": "direct algebraic Eq. (39), radial scaling; "
                                                         "flow increment inferred via elastic compliance"}[method],
                })
        # Refinement summary: endpoint ex=0.020 and differences.
        i = len(path) - 1
        fine_be_end = None  # filled after the fine level is processed
        be_end = be_steps[i]["stress"]
        for method, steps in (("native_projected", native_steps), ("modal_be_reference", be_steps),
                              ("constrained_3d_reference", con_steps), ("route39_reconstructed", r39_steps)):
            stress = steps[i]["stress"]
            LIT_REFINEMENT_ROWS.append({
                "refinement": level, "method": method, "endpoint_ex": path[i][0],
                "sigma_x": stress[0], "sigma_y": stress[1], "tau_xy": stress[2], "q": q_of(stress),
                "delta_vs_modal_be_same_level_mpa": max(abs(x - y) for x, y in zip(stress, be_end)),
            })
    # Cross-level deltas vs the finest-level modal BE endpoint.
    be_fine = next(r for r in LIT_REFINEMENT_ROWS
                   if r["refinement"] == REFINEMENTS[-1] and r["method"] == "modal_be_reference")
    for r in LIT_REFINEMENT_ROWS:
        r["delta_vs_fine_modal_be_mpa"] = max(abs(r["sigma_x"] - be_fine["sigma_x"]),
                                               abs(r["sigma_y"] - be_fine["sigma_y"]),
                                               abs(r["tau_xy"] - be_fine["tau_xy"]))
    # Route-39 persistence: difference vs BE at ex=0.020 must not shrink with refinement.
    r39_diffs = {r["refinement"]: r["delta_vs_modal_be_same_level_mpa"]
                 for r in LIT_REFINEMENT_ROWS if r["method"] == "route39_reconstructed"}
    SUMMARY["second_counterexample"]["route39_vs_be_at_0.020"] = r39_diffs
    be_diffs = {r["refinement"]: r["delta_vs_fine_modal_be_mpa"]
                for r in LIT_REFINEMENT_ROWS if r["method"] == "modal_be_reference"}
    SUMMARY["second_counterexample"]["modal_be_vs_fine_at_0.020"] = be_diffs


class TestScientificQualification(unittest.TestCase):
    maxDiff = None

    @classmethod
    def setUpClass(cls):
        collect_s235()
        collect_virgin()
        collect_paths()
        collect_newton()
        collect_covariance()
        collect_literature_path()

    def test_s235_literature_counterexample(self):
        rows = {r["method"]: r for r in S235_ROWS}
        r39 = rows["route39_reconstructed"]
        # Reconstructed route (39) matches the archived published values.
        self.assertLessEqual(max(abs(a - b) for a, b in zip(
            (r39["sigma_x"], r39["sigma_y"], r39["tau_xy"]), sr.ARCHIVED_S235_ROUTE39)), 1e-6)
        be = rows["modal_be_reference"]
        nat = rows["native_projected"]
        # Native matches exact discrete BE; route (39) is a discriminating counterexample.
        self.assertLessEqual(nat["delta_vs_modal_be_mpa"], STRESS_TOL_PROJECTED)
        self.assertGreater(r39["delta_vs_modal_be_mpa"], 1.0)
        self.assertAlmostEqual(be["q"], FY, delta=1e-9)
        print(f"\nS235: route39 delta vs BE = {r39['delta_vs_modal_be_mpa']:.6f} MPa, "
              f"native delta = {nat['delta_vs_modal_be_mpa']:.3g} MPa")

    def test_virgin_campaign(self):
        s = SUMMARY["virgin"]
        self.assertEqual(s["states"], VIRGIN_STATES)
        self.assertGreater(s["plastic"], 19000)   # both regimes covered
        self.assertGreater(s["elastic"], 0)
        self.assertLessEqual(s["worst_err_mpa"], STRESS_TOL_PROJECTED)
        self.assertLessEqual(s["constrained3d_worst_err_mpa"], STRESS_TOL_CONSTRAINED)
        for row in VIRGIN_ROWS:
            self.assertLessEqual(row["err_mpa"], STRESS_TOL_PROJECTED)
            if row["plastic"]:
                self.assertLessEqual(row["yield_residual"], YIELD_TOL)
            # Full-coverage constrained 3D comparison on every archived state.
            self.assertIsNotNone(row["constrained3d_err_mpa"])
            self.assertLessEqual(row["constrained3d_err_mpa"], STRESS_TOL_CONSTRAINED)
        self.assertEqual(s["constrained3d_comparisons"], VIRGIN_STATES)
        print(f"\nvirgin: {s['states']} states ({s['plastic']} plastic), worst err "
              f"{s['worst_err_mpa']:.3g} MPa, constrained3d full coverage "
              f"({s['constrained3d_comparisons']} comparisons) worst {s['constrained3d_worst_err_mpa']:.3g} MPa")

    def test_incremental_campaign(self):
        s = SUMMARY["incremental"]
        self.assertEqual(s["total_increments"], (N_PATHS + N_PATHS // 2) * PATH_INCREMENTS)
        self.assertGreater(s["plastic_increments"], 5000)
        self.assertLess(s["plastic_increments"], s["total_increments"])  # elastic regime covered too
        self.assertLessEqual(s["worst_err_mpa"], STRESS_TOL_PROJECTED)
        self.assertLessEqual(s["worst_yield_residual"], YIELD_TOL)
        self.assertLessEqual(s["worst_alpha_error"], ALPHA_TOL)
        # Full-coverage constrained 3D comparison on every archived increment.
        self.assertEqual(s["constrained3d_comparisons"], s["total_increments"])
        self.assertLessEqual(s["constrained3d_worst_err_mpa"], STRESS_TOL_CONSTRAINED)
        for row in PATH_ROWS:
            self.assertLessEqual(row["constrained3d_err_mpa"], STRESS_TOL_CONSTRAINED)
        print(f"\nincremental: {s['total_increments']} increments ({s['plastic_increments']} plastic), "
              f"worst err {s['worst_err_mpa']:.3g} MPa, worst yield res {s['worst_yield_residual']:.3g}, "
              f"worst alpha err {s['worst_alpha_error']:.3g}, constrained3d full coverage "
              f"({s['constrained3d_comparisons']}) worst {s['constrained3d_worst_err_mpa']:.3g} MPa")

    def test_newton_campaign(self):
        agg = SUMMARY["newton"]
        for start in ("zero", "lower"):
            self.assertEqual(agg[start]["total_failures"], 0, msg=start)
            self.assertEqual(agg[start]["total_bracket_violations"], 0, msg=start)
        # Lower bound is exact for the zero-mean mode (pure deviatoric/shear).
        for r in NEWTON_ROWS:
            if str(r.get("config", "")) in ("special:pure_deviatoric", "special:pure_shear"):
                self.assertEqual(r["lower_iterations"], 0)
        lower_max = agg["lower"]["max_iterations_overall"]
        zero_max = agg["zero"]["max_iterations_overall"]
        paired = agg["paired"]
        print(f"\nNewton: zero-start max {zero_max}, lower-bound max {lower_max}; "
              f"failures/violations zero for both starts")
        print(f"Newton paired ({paired['plastic_trials']} identical trials): mean "
              f"lower-minus-zero {paired['mean_lower_minus_zero']:.4f}, max {paired['max_lower_minus_zero']}, "
              f"min {paired['min_lower_minus_zero']}, lower worse in {paired['cases_lower_worse_than_zero']} cases, "
              f"failures zero/lower {paired['zero_failures']}/{paired['lower_failures']}")
        self.assertLessEqual(lower_max, zero_max + 2)  # lower bound never materially worse
        self.assertEqual(paired["zero_failures"], 0)
        self.assertEqual(paired["lower_failures"], 0)
        # Paired per-trial check: no trial state requires more corrections from
        # the lower-bound start than from zero (negative differences mean the
        # lower bound needed fewer corrections, which is the expected direction).
        self.assertEqual(paired["cases_lower_worse_than_zero"], 0)

    def test_rotational_covariance(self):
        cov = SUMMARY["covariance"]
        self.assertLessEqual(cov["worst_rel_diff"], COVARIANCE_TOL)
        self.assertLessEqual(cov["worst_ep_vector_rel_diff"], COVARIANCE_TOL)
        self.assertLessEqual(cov["worst_ep_tensor_rel_diff"], COVARIANCE_TOL)
        self.assertLessEqual(cov["worst_alpha_rel_diff"], COVARIANCE_TOL)
        self.assertLessEqual(cov["worst_tangent_rel_diff"], COVARIANCE_TOL)
        self.assertLessEqual(cov["conjugacy_max_deviation_RsTRe_I"], 1e-12)
        for row in COVARIANCE_ROWS:
            self.assertLessEqual(row["rel_diff"], COVARIANCE_TOL, msg=f"{row['case']} {row['theta_deg']}")
            self.assertLessEqual(row["ep_rel_diff"], COVARIANCE_TOL, msg=f"ep {row['case']} {row['theta_deg']}")
            self.assertLessEqual(row["ep_tensor_rel_diff"], COVARIANCE_TOL, msg=f"epT {row['case']} {row['theta_deg']}")
            self.assertLessEqual(row["alpha_rel_diff"], COVARIANCE_TOL, msg=f"alpha {row['case']} {row['theta_deg']}")
            self.assertLessEqual(row["tangent_rel_diff"], COVARIANCE_TOL, msg=f"C {row['case']} {row['theta_deg']}")
        print(f"\ncovariance: {len(COVARIANCE_ROWS)} evaluations; worst rel diffs: stress {cov['worst_rel_diff']:.3g}, "
              f"ep vector {cov['worst_ep_vector_rel_diff']:.3g}, ep tensor {cov['worst_ep_tensor_rel_diff']:.3g}, "
              f"alpha {cov['worst_alpha_rel_diff']:.3g}, tangent {cov['worst_tangent_rel_diff']:.3g}")

    def test_second_counterexample_values(self):
        sc = SUMMARY["second_counterexample"]
        # Analytical first yield ~ (352.1, -82.8) MPa.
        self.assertAlmostEqual(sc["first_yield_stress"][0], 352.1, delta=0.05)
        self.assertAlmostEqual(sc["first_yield_stress"][1], -82.8, delta=0.05)
        fine = REFINEMENTS[-1]
        at = {(r["eval_point"], r["method"]): r for r in LIT_PATH_ROWS if r["refinement"] == fine}
        # Native vs modal BE at every evaluation point.
        for point in ("first_yield", "ex=0.005", "ex=0.01", "ex=0.02"):
            nat = at[(point, "native_projected")]
            be = at[(point, "modal_be_reference")]
            self.assertLessEqual(nat["delta_vs_modal_be_mpa"], STRESS_TOL_PROJECTED, msg=point)
            con = at[(point, "constrained_3d_reference")]
            self.assertLessEqual(con["delta_vs_modal_be_mpa"], STRESS_TOL_CONSTRAINED, msg=point)
        # Route (39) stays on the elastic ray: equal to the first-yield stress.
        for point in ("ex=0.005", "ex=0.01", "ex=0.02"):
            r39 = at[(point, "route39_reconstructed")]
            self.assertLessEqual(abs(r39["sigma_x"] - sc["first_yield_stress"][0]), 1e-9, msg=point)
            self.assertLessEqual(abs(r39["sigma_y"] - sc["first_yield_stress"][1]), 1e-9, msg=point)
            self.assertAlmostEqual(r39["q"], FY2, delta=1e-9, msg=point)
        # Exact BE tends toward the uniaxial-stress asymptote (400, 0) but the
        # finite endpoint is not asserted to equal it exactly.
        end = at[("ex=0.02", "modal_be_reference")]
        print(f"\nsecond counterexample at ex=0.02 (fine): modal BE = "
              f"({end['sigma_x']:.6f}, {end['sigma_y']:.6f}), q={end['q']:.9f}; "
              f"route39 = ({at[('ex=0.02', 'route39_reconstructed')]['sigma_x']:.6f}, "
              f"{at[('ex=0.02', 'route39_reconstructed')]['sigma_y']:.6f})")
        self.assertGreater(end["sigma_x"], 395.0)
        self.assertLess(abs(end["sigma_y"]), 5.0)
        self.assertNotEqual((end["sigma_x"], end["sigma_y"]), (400.0, 0.0))  # not the exact asymptote

    def test_increment_refinement(self):
        sc = SUMMARY["second_counterexample"]
        r39 = sc["route39_vs_be_at_0.020"]
        # Persistent algorithmic difference: route39 vs BE does not vanish under refinement.
        self.assertGreater(min(r39.values()), 30.0)
        self.assertLess(max(r39.values()) / min(r39.values()), 1.5)
        # Finite-step integration error of the consistent updates decreases
        # toward the fine-increment reference.
        be = sc["modal_be_vs_fine_at_0.020"]
        self.assertLessEqual(be[REFINEMENTS[-1]], 1e-9)
        self.assertLess(be[REFINEMENTS[1]], be[REFINEMENTS[0]])
        print(f"\nrefinement at ex=0.02: route39-vs-BE {r39}; modalBE-vs-fine {be}")


def export_results():
    RESULTS.mkdir(parents=True, exist_ok=True)

    def write_csv(name, rows, fields):
        with (RESULTS / name).open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)

    write_csv("s235_literature_counterexample.csv", S235_ROWS,
              ["method", "sigma_x", "sigma_y", "tau_xy", "q", "delta_vs_modal_be_mpa", "provenance"])
    write_csv("virgin_campaign.csv", VIRGIN_ROWS,
              ["index", "strain", "plastic", "native_stress", "reference_stress", "err_mpa",
               "q_native", "yield_residual", "constrained3d_err_mpa"])
    write_csv("incremental_campaign.csv", PATH_ROWS,
              ["family", "path", "increment", "strain", "plastic", "native_stress", "reference_stress",
               "err_mpa", "constrained3d_err_mpa", "q_native", "yield_residual", "alpha_native",
               "alpha_reference", "alpha_error", "kappa_reference"])
    write_csv("newton_convergence.csv", NEWTON_ROWS,
              ["config", "seed", "start", "plastic_trials", "failures", "bracket_violations",
               "max_iterations", "mean_iterations", "p50", "p99",
               "zero_iterations", "zero_converged", "zero_in_bracket", "zero_kappa",
               "lower_iterations", "lower_converged", "lower_in_bracket", "lower_kappa"])
    write_csv("newton_paired.csv", NEWTON_PAIRED_ROWS,
              ["strain", "q_trial", "zero_iterations", "lower_iterations", "iterations_lower_minus_zero",
               "zero_converged", "lower_converged", "kappa_zero", "kappa_lower"])
    write_csv("rotational_covariance.csv", COVARIANCE_ROWS,
              ["case", "theta_deg", "sigma_base", "sigma_rotated_native", "sigma_rotated_expected",
               "abs_diff_mpa", "rel_diff",
               "ep_vector_base", "ep_vector_rotated_native", "ep_vector_rotated_expected", "ep_rel_diff",
               "ep_tensor_base", "ep_tensor_rotated_native", "ep_tensor_rotated_expected", "ep_tensor_rel_diff",
               "alpha_base", "alpha_rotated_native", "alpha_rel_diff",
               "tangent_base", "tangent_rotated_native", "tangent_rotated_expected", "tangent_rel_diff"])
    write_csv("literature_path_comparison.csv", LIT_PATH_ROWS,
              ["refinement", "method", "eval_point", "ex", "sigma_x", "sigma_y", "tau_xy", "q",
               "yield_residual", "flow_residual", "flow_residual_basis", "delta_vs_modal_be_mpa", "provenance"])
    write_csv("literature_path_refinement.csv", LIT_REFINEMENT_ROWS,
              ["refinement", "method", "endpoint_ex", "sigma_x", "sigma_y", "tau_xy", "q",
               "delta_vs_modal_be_same_level_mpa", "delta_vs_fine_modal_be_mpa"])
    write_csv("literature_path_curves.csv", LIT_CURVE_ROWS,
              ["refinement", "method", "increment", "ex", "ey", "sigma_x", "sigma_y", "tau_xy", "q"])

    def sha(path):
        return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()

    SUMMARY["acceptance"] = {
        "projected_stress_abs_MPa": STRESS_TOL_PROJECTED,
        "constrained3d_abs_MPa": STRESS_TOL_CONSTRAINED,
        "yield_residual": YIELD_TOL, "flow_residual": FLOW_TOL, "alpha": ALPHA_TOL,
        "covariance_rel": COVARIANCE_TOL,
    }
    SUMMARY["seeds"] = {"virgin": SEED_VIRGIN, "paths": SEED_PATHS, "newton": SEED_NEWTON}
    SUMMARY["companion_provenance"] = {
        "note": "radial_return_J2_v1.1(1).zip was not present in this working environment "
                "(owner network share inaccessible from the sandbox); the companion scripts were "
                "therefore NOT rerun byte-identically. Documented original SHA-256 from "
                "docs/VERIFICATION_PLAN.md rev 7 are recorded here as provenance; all Task 04 "
                "numbers below are newly reproduced with the independent references in "
                "verification/scientific_reference.py or measured natively.",
        "j2_verify.py_sha256_documented": "257a4231596d737e9de276fd318a682cf659215db764ffdfa133b37acecc1517",
        "finite_strain_verify.py_sha256_documented": "583c4094b5cc575ad126aca8ca7671b541eccee5f23fea310f81686b72dfc025",
        "archived_results_quoted_from": "WORK_PLAN.md rev 7 / docs/VERIFICATION_PLAN.md rev 7 "
                                          "(short small-strain 42/42 and finite-strain 24/24 rerun during "
                                          "the roadmap revision; full small-strain campaign archived, not rerun)",
    }
    (RESULTS / "summary.json").write_text(json.dumps(SUMMARY, indent=2) + "\n", encoding="utf-8")

    metadata = {
        "task": "04 scientific qualification (three-component plane-stress J2, H=0)",
        "kratos_version": KM.Kernel.Version(),
        "kratos_pin": "96bad120e292818e24589cb5edc5a1237c89c550 v10.4.3 Release",
        "python": sys.version, "platform": platform.platform(),
        "material_default": {"YOUNG_MODULUS_MPa": E, "POISSON_RATIO": NU, "YIELD_STRESS_MPa": FY,
                             "isotropic_hardening_MPa": 0.0},
        "second_counterexample_material": {"YOUNG_MODULUS_MPa": E2, "POISSON_RATIO": NU2,
                                           "YIELD_STRESS_MPa": FY2},
        "convention": "strain=[exx,eyy,gamma_xy] engineering shear; stress=[sxx,syy,tau_xy]; N, mm, MPa",
        "native_law": "PlaneStressJ2ProjectedLaw (lower-bound Newton start kappa=(q/fy-1)/b, max 16 "
                      "iterations, residual rel tol 1e-12; iteration count not exposed by the public "
                      "interface -- code-inspected, recorded separately from replica counts)",
        "references": "verification/scientific_reference.py: modal BE bisection (200 it), constrained 3D "
                      "radial return (ez bisection), reconstructed route (39), Newton zero/lower campaign",
        "reproduction": "wsl bash scripts/run_scientific_qualification.sh (Debian WSL2, pinned install); "
                        "plots: python3 scripts/plot_scientific_qualification.py",
        "task05_corrections": {
            "3.1_paired_newton": "newton_campaign now draws one shared trial sequence and solves both "
                                 "initializations on identical trials; per-trial paired counts in newton_paired.csv; "
                                 "counts remain numerical replica measurements, not observed native iterations",
            "3.2_constrained3d_coverage": "constrained 3D reference now covers all 20000 virgin states and all "
                                          "15000 incremental increments (previously 800-state subset); exact counts "
                                          "recorded in summary.json",
            "3.3_covariance": "covariance diagnostics extended to committed plastic strain vector and 3x3 tensor, "
                              "equivalent plastic strain, and the algorithmic tangent via C' = R_s C R_s^T with "
                              "R_e = R_s^{-T} (verified numerically); engineering-Voigt transform not assumed orthogonal",
            "3.4_literature_residuals": "flow_residual is computed where an update and flow increment are defined "
                                        "(internal variable for native/modal/constrained-3D; inferred through elastic "
                                        "compliance and labelled for route 39), 'NA' otherwise; yield_residual is the "
                                        "signed computed (q-fy)/fy on every row; no zero placeholders",
        },
        "sha256": {p.name: sha(p) for p in sorted(RESULTS.glob("*.csv")) + [RESULTS / "summary.json"]},
        "source_sha256": {p: sha(ROOT / p) for p in (
            "verification/scientific_reference.py", "tests/test_scientific_qualification.py",
            "scripts/plot_scientific_qualification.py")},
    }
    (RESULTS / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")


def main():
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(TestScientificQualification)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    if result.wasSuccessful():
        export_results()
        print(f"\nWrote {sorted(p.name for p in RESULTS.glob('*'))}")
        return 0
    return 1


if __name__ == "__main__":
    sys.exit(main())
