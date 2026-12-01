"""Task 04 — independent scientific reference implementations (pure stdlib Python).

No Kratos import: this module runs anywhere and stays independent of the
production C++ laws. It collects the Python references used by the Task 04
scientific qualification:

- plane-stress elastic map, von Mises q and flow gradient (reused from
  verification.stock_replay, the Task 01/02 harness);
- exact discrete modal backward-Euler (bisection) return for the
  three-component plane-stress J2 problem, H = 0;
- independent constrained 3D radial-return reference (per-increment bisection
  of the out-of-plane strain enforcing final sigma_zz = 0);
- direct algebraic reconstruction of van 't Hof et al. (2023) Eq. (39) as a
  purely radial scaling sigma = (fy/q_trial) sigma_trial (validated against
  the archived S235 values 264.395657 / 79.318697 MPa); the archived Eq. (41)
  values are quoted from docs/s235_reference_output.txt, not reconstructed;
- scalar consistency Newton with configurable start (zero vs the analytical
  lower bound kappa_b = (q_trial/fy - 1)/b), identical residual tolerance and
  iteration counting, for the zero/lower-bound convergence campaign;
- in-plane rotation helpers for the rotational-covariance checks;
- the second 2023 verification loading path (ey = -0.5 ex, gamma_xy = 0).

Conventions: N, mm, MPa; strain (exx, eyy, gamma_xy) with engineering shear;
stress (sxx, syy, tau_xy). Modal split m = (sx+sy)/2, d = (sx-sy)/2, t = tau;
a = E/[3(1-nu)], b = 2G; q^2 = m^2 + 3(d^2 + t^2) = sx^2 - sx sy + sy^2 + 3 t^2.
"""

import math
import random

from verification.stock_replay import equivalent as q_of
from verification.stock_replay import gradient as flow_gradient


def ps_elastic(strain, E, nu):
    """Plane-stress elastic map, parameterized in (E, nu); the stock_replay
    variant uses fixed module constants, so the parameterized form lives here."""
    x, y, shear = strain
    c = E / (1.0 - nu * nu)
    return (c * (x + nu * y), c * (y + nu * x), E / (2.0 * (1.0 + nu)) * shear)

# ---------------------------------------------------------------------------
# modal backward-Euler reference (detailed per-increment record)
# ---------------------------------------------------------------------------


def modal_stiffnesses(E, nu):
    G = E / (2.0 * (1.0 + nu))
    return E / (3.0 * (1.0 - nu)), 2.0 * G, G


def modal_be_step(committed_stress, prev_strain, strain, E, nu, fy):
    """One exact discrete backward-Euler step; 200-iteration bisection solve of
    F(kappa) = m^2/(1+a k)^2 + 3(d^2+t^2)/(1+b k)^2 - fy^2 = 0 on the analytic
    bracket [(q/fy-1)/b, (q/fy-1)/a]. Returns stress, kappa, plastic flag,
    tensor plastic increment (xx, yy, zz, xy) and d_alpha."""
    a, b, _ = modal_stiffnesses(E, nu)
    de = tuple(x - y for x, y in zip(strain, prev_strain))
    trial = tuple(s + e for s, e in zip(committed_stress, ps_elastic(de, E, nu)))
    q_trial = q_of(trial)
    if q_trial <= fy:
        return {"stress": trial, "kappa": 0.0, "plastic": False,
                "dep": (0.0, 0.0, 0.0, 0.0), "dalpha": 0.0, "q_trial": q_trial}
    m, d, t = 0.5 * (trial[0] + trial[1]), 0.5 * (trial[0] - trial[1]), trial[2]
    ratio = q_trial / fy
    lo, hi = (ratio - 1.0) / b, (ratio - 1.0) / a
    for _ in range(200):
        kappa = 0.5 * (lo + hi)
        value = (m / (1.0 + a * kappa)) ** 2 + 3.0 * (d * d + t * t) / (1.0 + b * kappa) ** 2
        if value > fy * fy:
            lo = kappa
        else:
            hi = kappa
    kappa = 0.5 * (lo + hi)
    rm, rb = 1.0 / (1.0 + a * kappa), 1.0 / (1.0 + b * kappa)
    m, d, t = m * rm, d * rb, t * rb
    dep = (kappa * (m / 3.0 + d), kappa * (m / 3.0 - d), -2.0 * kappa * m / 3.0, kappa * t)
    return {"stress": (m + d, m - d, t), "kappa": kappa, "plastic": True,
            "dep": dep, "dalpha": (2.0 / 3.0) * fy * kappa, "q_trial": q_trial}


def modal_be_history(history, E, nu, fy):
    stress, prev = (0.0, 0.0, 0.0), (0.0, 0.0, 0.0)
    ep = (0.0, 0.0, 0.0, 0.0)
    alpha = 0.0
    for strain in history:
        step = modal_be_step(stress, prev, strain, E, nu, fy)
        prev = strain
        stress = step["stress"]
        ep = tuple(x + y for x, y in zip(ep, step["dep"]))
        alpha += step["dalpha"]
        yield {"strain": strain, "stress": stress, "kappa": step["kappa"],
               "plastic": step["plastic"], "ep": ep, "alpha": alpha,
               "dep": step["dep"], "q_trial": step["q_trial"]}


# ---------------------------------------------------------------------------
# independent constrained 3D radial-return reference (sigma_zz = 0 enforced by
# bisection of the out-of-plane strain after the 3D return)
# ---------------------------------------------------------------------------


def return_3d(eps6, ep6, E, nu, fy):
    """3D J2 radial return, perfect plasticity. Shear components tensorial."""
    lam = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu))
    G = E / (2.0 * (1.0 + nu))
    e = tuple(x - y for x, y in zip(eps6, ep6))
    tr = e[0] + e[1] + e[2]
    sig = [lam * tr + 2.0 * G * e[i] for i in range(3)] + [2.0 * G * e[3], 2.0 * G * e[4], 2.0 * G * e[5]]
    mean = (sig[0] + sig[1] + sig[2]) / 3.0
    s = [sig[i] - (mean if i < 3 else 0.0) for i in range(6)]
    q = math.sqrt(1.5 * sum(x * x for x in s[:3]) + 3.0 * sum(x * x for x in s[3:]))
    if q <= fy:
        return sig, ep6, 0.0, False
    dl = (q - fy) / (3.0 * G)
    n = [1.5 * x / q for x in s]
    sig = [sig[i] - 2.0 * G * dl * n[i] for i in range(6)]
    ep = tuple(ep6[i] + dl * n[i] for i in range(6))
    return sig, ep, dl, True


def constrained_3d_history(history, E, nu, fy):
    ep = (0.0,) * 6
    alpha = 0.0
    for ex, ey, gxy in history:
        def solve(ez):
            return return_3d((ex, ey, ez, gxy / 2.0, 0.0, 0.0), ep, E, nu, fy)
        ez_el = -nu / (1.0 - nu) * (ex + ey)
        lo, hi = ez_el - 1e-3, ez_el + 1e-3
        while solve(lo)[0][2] * solve(hi)[0][2] > 0.0:
            lo, hi = lo - (hi - lo), hi + (hi - lo)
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


# ---------------------------------------------------------------------------
# reconstructed published route: van 't Hof et al. (2023) Eq. (39), direct
# algebraic interpretation = purely radial scaling of the elastic trial.
# Validated against the archived S235 single-step values (264.395657,
# 79.318697) MPa to 1e-6. This is a reconstruction of the published equation,
# not of the authors' unpublished code.
# ---------------------------------------------------------------------------

ARCHIVED_S235_ROUTE39 = (264.395657, 79.318697, 0.0)
ARCHIVED_S235_ROUTE41 = (313.211970, 128.135011, 0.0)  # quoted, not reconstructed
ARCHIVED_S235_Q41 = 272.739620


def route39_step(committed_stress, prev_strain, strain, E, nu, fy):
    """Direct algebraic route (39): sigma = (fy / q_trial) sigma_trial.

    No plastic history is accumulated; the stress direction is the elastic
    ray of the trial state at every increment."""
    de = tuple(x - y for x, y in zip(strain, prev_strain))
    trial = tuple(s + e for s, e in zip(committed_stress, ps_elastic(de, E, nu)))
    q_trial = q_of(trial)
    if q_trial <= fy:
        return {"stress": trial, "plastic": False, "q_trial": q_trial}
    scale = fy / q_trial
    return {"stress": tuple(scale * x for x in trial), "plastic": True, "q_trial": q_trial}


def route39_history(history, E, nu, fy):
    stress, prev = (0.0, 0.0, 0.0), (0.0, 0.0, 0.0)
    for strain in history:
        step = route39_step(stress, prev, strain, E, nu, fy)
        prev = strain
        stress = step["stress"]
        yield {"strain": strain, "stress": stress, "plastic": step["plastic"],
               "q_trial": step["q_trial"]}


# ---------------------------------------------------------------------------
# scalar consistency Newton with configurable initialization
# ---------------------------------------------------------------------------


def consistency_residual(kappa, m, d, t, a, b, fy):
    da, db = 1.0 + a * kappa, 1.0 + b * kappa
    return m * m / (da * da) + 3.0 * (d * d + t * t) / (db * db) - fy * fy


def consistency_derivative(kappa, m, d, t, a, b):
    da, db = 1.0 + a * kappa, 1.0 + b * kappa
    return -2.0 * a * m * m / (da ** 3) - 6.0 * b * (d * d + t * t) / (db ** 3)


def newton_solve(trial, E, nu, fy, start="lower", rel_tol=1e-12, max_iter=64):
    """Newton on F(kappa)=0 with identical tolerance for any start in
    {'zero', 'lower'}. Returns kappa, iterations (Newton corrections), and
    whether the iterate stayed inside the analytic bracket [k_lower, k_upper]."""
    a, b, _ = modal_stiffnesses(E, nu)
    m, d, t = 0.5 * (trial[0] + trial[1]), 0.5 * (trial[0] - trial[1]), trial[2]
    q_trial = q_of(trial)
    k_lower = (q_trial / fy - 1.0) / b
    k_upper = (q_trial / fy - 1.0) / a
    kappa = 0.0 if start == "zero" else k_lower
    scale = max(fy * fy, 1.0)
    iterations = 0
    converged = False
    in_bracket = True
    for _ in range(max_iter):
        f = consistency_residual(kappa, m, d, t, a, b, fy)
        if abs(f) <= rel_tol * scale:
            converged = True
            break
        df = consistency_derivative(kappa, m, d, t, a, b)
        candidate = kappa - f / df
        if candidate < 0.0 or candidate > k_upper * (1.0 + 1e-12):
            in_bracket = False
        kappa = candidate
        iterations += 1
    return {"kappa": kappa, "iterations": iterations, "converged": converged, "in_bracket": in_bracket}


def newton_campaign(seed, n_trials, E, nu, fy, strain_sd=0.004):
    """Paired zero- vs lower-bound-start Newton campaign over seeded virgin
    trial states. Both initialization strategies receive exactly the same
    trial states (one shared sample sequence); per-trial paired iteration
    counts and their differences are returned alongside the per-start
    aggregates. Returns {"stats": {start: {...}}, "paired": [rows]} where each
    paired row carries the trial, both iteration counts and the difference
    (lower minus zero). These are numerical replica measurements of the
    reference Newton, not directly observed native iteration counts."""
    rng = random.Random(seed)
    trials = []
    for _ in range(n_trials):
        strain = (rng.gauss(0.0, strain_sd), rng.gauss(0.0, strain_sd), rng.gauss(0.0, strain_sd))
        trial = ps_elastic(strain, E, nu)
        if q_of(trial) <= fy:
            continue
        trials.append((strain, trial))
    stats = {}
    paired = []
    per_start = {start: {"iters": [], "failures": 0, "bracket_violations": 0} for start in ("zero", "lower")}
    for strain, trial in trials:
        results = {start: newton_solve(trial, E, nu, fy, start=start) for start in ("zero", "lower")}
        for start, res in results.items():
            per_start[start]["iters"].append(res["iterations"])
            per_start[start]["failures"] += 0 if res["converged"] else 1
            per_start[start]["bracket_violations"] += 0 if res["in_bracket"] else 1
        paired.append({
            "strain": strain, "q_trial": q_of(trial),
            "zero_iterations": results["zero"]["iterations"],
            "lower_iterations": results["lower"]["iterations"],
            "iterations_lower_minus_zero": results["lower"]["iterations"] - results["zero"]["iterations"],
            "zero_converged": results["zero"]["converged"],
            "lower_converged": results["lower"]["converged"],
            "kappa_zero": results["zero"]["kappa"], "kappa_lower": results["lower"]["kappa"],
        })
    for start, data in per_start.items():
        iters = sorted(data["iters"])
        stats[start] = {
            "plastic_trials": len(iters),
            "failures": data["failures"],
            "bracket_violations": data["bracket_violations"],
            "max_iterations": iters[-1] if iters else 0,
            "mean_iterations": sum(iters) / len(iters) if iters else 0.0,
            "p50": iters[len(iters) // 2] if iters else 0,
            "p99": iters[int(0.99 * (len(iters) - 1))] if iters else 0,
        }
    return {"stats": stats, "paired": paired}


# ---------------------------------------------------------------------------
# in-plane rotation (engineering Voigt) and the second 2023 verification path
# ---------------------------------------------------------------------------


def rotate_voigt(v, theta):
    """Rotate a plane-stress STRAIN vector (exx, eyy, gamma_xy, engineering
    shear) by theta about z: e' = R e R^T with R = [[c,-s],[s,c]]."""
    c, s = math.cos(theta), math.sin(theta)
    x, y, g = v
    return (c * c * x + s * s * y - c * s * g,
            s * s * x + c * c * y + c * s * g,
            2.0 * c * s * (x - y) + (c * c - s * s) * g)


def rotate_stress(v, theta):
    """Rotate a plane-stress STRESS vector (sxx, syy, tau_xy, tensorial shear)
    by theta about z: s' = R s R^T. Distinct from the engineering-strain rule
    in the shear factor; preserves q = sqrt(sx^2 - sx sy + sy^2 + 3 tau^2)."""
    c, s = math.cos(theta), math.sin(theta)
    x, y, t = v
    return (c * c * x + s * s * y - 2.0 * c * s * t,
            s * s * x + c * c * y + 2.0 * c * s * t,
            c * s * (x - y) + (c * c - s * s) * t)


def rotation_matrices(theta):
    """Engineering-Voigt in-plane rotation operators about z.

    Returns (R_e, R_s) with eps' = R_e eps (engineering shear strain) and
    sig' = R_s sig (tensorial shear stress). Work conjugacy requires
    R_s^T R_e = I, i.e. R_e = R_s^{-T}; neither operator is orthogonal in the
    engineering-Voigt basis. The algorithmic tangent therefore transforms as
    C' = R_s C R_e^{-1} = R_s C R_s^T (derived from the stress and strain
    operators, not from an assumed orthogonality)."""
    c, s = math.cos(theta), math.sin(theta)
    R_e = ((c * c, s * s, -c * s), (s * s, c * c, c * s), (2.0 * c * s, -2.0 * c * s, c * c - s * s))
    R_s = ((c * c, s * s, -2.0 * c * s), (s * s, c * c, 2.0 * c * s), (c * s, -c * s, c * c - s * s))
    return R_e, R_s


def mat_mul(A, B):
    return tuple(tuple(sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0])))
                 for i in range(len(A)))


def mat_transpose(A):
    return tuple(tuple(A[j][i] for j in range(len(A))) for i in range(len(A[0])))


def rotate_tangent(C, theta):
    """Rotate a 3x3 engineering-Voigt tangent C' = R_s C R_s^T."""
    _, R_s = rotation_matrices(theta)
    return mat_mul(mat_mul(R_s, C), mat_transpose(R_s))


def rotate_tensor3(T, theta):
    """Rotate a symmetric 3x3 tensor T' = R T R^T with the Cartesian R."""
    c, s = math.cos(theta), math.sin(theta)
    R = ((c, -s, 0.0), (s, c, 0.0), (0.0, 0.0, 1.0))
    return mat_mul(mat_mul(R, T), mat_transpose(R))


def infer_dep_elastic_compliance(trial, stress, E, nu):
    """Plastic increment inferred through the plane-stress elastic compliance,
    dep = C_ps^{-1} (trial - stress), for reconstructed stress-only algorithms
    that do not produce an internal plastic variable. Returns engineering
    Voigt (dep_xx, dep_yy, gamma_p_xy). Marked as inferred, not internal."""
    c = E / (1.0 - nu * nu)
    G = E / (2.0 * (1.0 + nu))
    ds = (trial[0] - stress[0], trial[1] - stress[1], trial[2] - stress[2])
    det = c * c - (c * nu) ** 2
    x = (c * ds[0] - c * nu * ds[1]) / det
    y = (c * ds[1] - c * nu * ds[0]) / det
    g = ds[2] / G
    return (x, y, g)


def second_counterexample_path(ex_end, increments_per_percent):
    """Prescribed strain path ey = -0.5 ex, gamma_xy = 0 from a virgin state,
    uniform increments: increments_per_percent per 1% axial strain."""
    n = max(1, int(round(ex_end / 0.01 * increments_per_percent)))
    return [(ex_end * (i + 1) / n, -0.5 * ex_end * (i + 1) / n, 0.0) for i in range(n)]


def first_yield_state(E, nu, fy, ex_end=0.02):
    """Analytical first yield on the ey = -0.5 ex path: elastic direction
    (1-nu/2, nu-1/2, 0) normalized to the von Mises surface."""
    C = E / (1.0 - nu * nu)
    dx, dy = 1.0 - 0.5 * nu, nu - 0.5
    q_per_ex = C * math.sqrt(dx * dx - dx * dy + dy * dy)
    ex_y = fy / q_per_ex
    return ex_y, (C * dx * ex_y, C * dy * ex_y, 0.0)
