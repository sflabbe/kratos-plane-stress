"""Exact and discrete virgin/proportional shear controls for Task 07b-A."""

import math

import numpy as np

E, NU, FY, H = 210000.0, 0.3, 235.0, 2.0
G = E / (2 * (1 + NU))
TY = FY / math.sqrt(3)
K_PHYS = 5 / 6
PROFILES = ("U", "C", "P")
COUNTS = (3, 5, 9, 17, 33, 65, 257)
RATIOS = (0.5, 1, 2, 5, 10, 20, 50, 100)


def eta(ratio):
    return 1 / (1 + 0.1 * ratio**2)


def simpson(count):
    assert count >= 3 and count % 2 == 1
    xi = np.linspace(1., -1., count)
    weights = np.ones(count)
    weights[1:-1:2] = 4
    weights[2:-1:2] = 2
    return xi, weights * (H / weights.sum())


def amplitude(model):
    return {"U": 1., "C": math.sqrt(K_PHYS), "P": math.sqrt(K_PHYS / (8 / 15))}[model]


def profile(model, xi, scale=1, weights=None):
    shape = 1 - xi**2 if model == "P" else np.ones_like(xi)
    c = amplitude(model) if weights is None else math.sqrt(K_PHYS * H / (weights @ shape**2))
    return scale * c * shape


def moments(model, scale=1):
    a = scale * amplitude(model)
    if model == "P":
        return H * a * 2 / 3, H * a**2 * 8 / 15
    return H * a, H * a**2


def monotonic(model, gamma, scale=1):
    """Analytical integrals, including the moving elastic/plastic boundary."""
    a = amplitude(model) * scale
    f1, f2 = moments(model, scale)
    magnitude = abs(gamma)
    peak = G * a * magnitude
    if peak <= TY:
        x = p1 = p2 = 0.
    elif model == "P":
        x = math.sqrt(1 - TY / peak)
        p1 = H * a * (x - x**3 / 3)
        p2 = H * a**2 * (x - 2 * x**3 / 3 + x**5 / 5)
    else:
        x, p1, p2 = 1., f1, f2
    q = G * magnitude * (f2 - p2) + TY * p1
    direct = G * magnitude * (f1 - p1) + TY * H * x
    sign = math.copysign(1, gamma)
    return dict(q=sign * q, direct=sign * direct, tangent=G * (f2 - p2),
                energy=0.5 * (G * magnitude**2 * (f2 - p2) + TY**2 / G * H * x),
                dissipation=TY * max(0., magnitude * p1 - TY / G * H * x),
                plastic_thickness_fraction=x)


def invert_force(model, force, scale):
    """Smallest strain on the virgin branch. A parabolic capacity is asymptotic."""
    capacity = TY * moments(model, scale)[0]
    if force > capacity or (model == "P" and force >= capacity):
        return None
    if model != "P":
        return force / (G * moments(model, scale)[1])
    lower, upper = 0., TY / (G * scale * amplitude(model))
    while monotonic(model, upper, scale)["q"] < force:
        upper *= 2
    for _ in range(60):
        middle = (upper + lower) / 2
        if monotonic(model, middle, scale)["q"] < force:
            lower = middle
        else:
            upper = middle
    return (lower + upper) / 2


def discrete(gamma, f, w):
    strain = f * gamma
    stress = np.clip(G * strain, -TY, TY)
    active = np.abs(G * strain) > TY
    return dict(q=w @ (f * stress), direct=w @ stress, tangent=G * (w @ (f**2 * ~active)),
                energy=w @ (stress**2 / (2 * G)), dissipation=TY * (w @ np.abs(strain - stress / G)),
                plastic_thickness_fraction=w @ active / H)


def counterterm(model, gamma, factor):
    """Illustrative S2 potential with the negative quadratic elastic correction."""
    response = monotonic(model, gamma)
    reduction = (1 - factor) * G * moments(model)[1]
    return response | dict(q=response["q"] - reduction * gamma, tangent=response["tangent"] - reduction,
                           energy=response["energy"] - .5 * reduction * gamma**2)


def counterterm_peak(model, factor):
    first = TY / (G * amplitude(model))
    if model != "P":
        return first
    lower, upper = first, 2 * first
    while counterterm(model, upper, factor)["tangent"] > 0.:
        upper *= 2
    for _ in range(60):
        middle = (lower + upper) / 2
        if counterterm(model, middle, factor)["tangent"] > 0.:
            lower = middle
        else:
            upper = middle
    return (lower + upper) / 2


def counterterm_force(model, factor, peak, force):
    if force > counterterm(model, peak, factor)["q"]:
        return None
    lower, upper = 0., peak
    for _ in range(60):
        middle = (lower + upper) / 2
        if counterterm(model, middle, factor)["q"] < force:
            lower = middle
        else:
            upper = middle
    return (lower + upper) / 2


def run(sink, limits):
    check = sink.check
    for model in (*PROFILES, "S"):
        if model == "S":
            stiffness = K_PHYS * eta(math.sqrt(2) / H) * G * H
            sink.add("elastic_shear_comparison", model=model, stiffness=stiffness, stiffness_over_Gh=stiffness / (G * H),
                     direct_stiffness="", source="stock formula; native response checked in mixed campaign")
            for name in ("first_yield_comparison", "plastic_capacity_comparison"):
                sink.add(name, model=model, gamma="", q="", direct="", location="",
                         status="elastic shear; no pure-shear yield or finite capacity")
            continue
        f1, f2 = moments(model)
        stiffness = G * f2
        check("analytical_elastic", abs(f2 / H - (1 if model == "U" else K_PHYS)), limits["analytical_elastic_relative"])
        sink.add("elastic_shear_comparison", model=model, stiffness=stiffness, stiffness_over_Gh=f2 / H,
                 direct_stiffness=G * f1, source="continuous analytical")
        first = TY / (G * amplitude(model))
        sink.add("first_yield_comparison", model=model, gamma=first, q=first * stiffness, direct=first * G * f1,
                 location="midplane" if model == "P" else "all layers", status="continuous analytical pure shear")
        sink.add("plastic_capacity_comparison", model=model, gamma=first if model != "P" else "",
                 q=TY * f1, direct=TY * H, location="uniform saturation" if model != "P" else "asymptotic interior saturation",
                 status="continuous analytical pure shear")
        # Use a Gauss rule on each side of the exact front to check the closed form.
        points, weights = np.polynomial.legendre.leggauss(12)
        for gamma in np.unique(np.r_[np.linspace(0., 0.008, 101), first, 1.01 * first, 2.3 * first]):
            exact = monotonic(model, gamma)
            x = exact["plastic_thickness_fraction"]
            f = profile(model, np.r_[x * (1 + points) / 2, x + (1 - x) * (1 + points) / 2])
            w = H / 2 * np.r_[x * weights, (1 - x) * weights]
            numerical = discrete(gamma, f, w)
            for key, value in exact.items():
                # The elastic-side tangent is the left derivative at a uniform transition.
                if gamma == first and key in ("tangent", "plastic_thickness_fraction"):
                    continue
                check(f"analytical_{key}", abs(numerical[key] - value) / max(1., abs(value)),
                      limits["analytical_pure_shear_relative"])
            residual = gamma - exact["q"] / stiffness
            zero_energy = exact["energy"] - exact["q"]**2 / (2 * stiffness)
            sink.add("analytical_pure_shear", model=model, gamma=gamma, **exact, unloading_stiffness=stiffness,
                     zero_force_residual_gamma=residual, zero_force_energy=zero_energy)
            sink.add("direct_generalized_resultant_comparison", model=model, gamma=gamma, q=exact["q"],
                     direct=exact["direct"], difference=exact["q"] - exact["direct"],
                     ratio=exact["q"] / exact["direct"] if gamma else "")
    for count in COUNTS:
        xi, w = simpson(count)
        for model in PROFILES:
            for policy in ("continuous", "discrete") if model == "P" else ("continuous",):
                f = profile(model, xi, weights=w if policy == "discrete" else None)
                k = G * (w @ f**2)
                f1, f2 = moments(model)
                sink.add("shear_profile_normalization", model=model, layers=count, policy=policy,
                         amplitude=max(f), weight_sum=w.sum(), stiffness=k, relative_error=k / (G * f2) - 1,
                         top=f[0], bottom=f[-1])
                expected_error = 4 / (count - 1)**4 if model == "P" and policy == "continuous" else 0.
                check("discrete_elastic", abs(k / (G * f2) - 1 - expected_error),
                      limits["analytical_elastic_relative"])
                for gamma in (0.0007, 0.0015, 0.0024, 0.004, 0.008):
                    exact = monotonic(model, gamma)
                    sampled = discrete(gamma, f, w)
                    sink.add("thickness_quadrature_refinement", model=model, policy=policy, layers=count,
                             gamma=gamma, first_yield=TY / (G * max(f)), capacity=TY * (w @ f),
                             direct_capacity=TY * w[f > 0].sum(),
                             saturation_gamma=TY / (G * min(f[f > 0])),
                             **sampled, **{f"continuous_{key}": val for key, val in exact.items()})

    for model in PROFILES:
        common_cap = TY * moments(model, math.sqrt(eta(max(RATIOS))))[0]
        for ratio in RATIOS:
            factor = eta(ratio)
            for approach, scale in (("S1", math.sqrt(factor)), ("S2_counterterm", 1.), ("S3", 1.)):
                f1, f2 = moments(model, scale)
                first = TY / (G * amplitude(model) * scale)
                stiffness = G * f2
                capacity = TY * f1
                peak = None
                if approach == "S2_counterterm":
                    peak = counterterm_peak(model, factor)
                    capacity = None
                    stiffness *= factor
                for mode, targets in (("strain", (.0007, .0015, .0024, .005, .012)),
                                      ("force", (.8 * common_cap, .98 * common_cap, .5 * TY * moments(model)[0],
                                                 .9 * TY * moments(model)[0]))):
                    for target in targets:
                        if mode == "strain":
                            gamma = target
                        else:
                            gamma = (invert_force(model, target, scale) if peak is None else
                                     counterterm_force(model, factor, peak, target))
                        response = {} if gamma is None else (monotonic(model, gamma, scale) if peak is None else
                                                             counterterm(model, gamma, factor))
                        if mode == "force" and response:
                            check("force_inversion", abs(response["q"] - target), 1e-10)
                        sink.add("stabilization_scale_comparison", model=model, approach=approach, ratio=ratio,
                                 eta=factor, mode=mode, target=target, gamma=gamma,
                                 stiffness=stiffness, local_peak=None if gamma is None else scale * amplitude(model) * gamma,
                                 first_gamma=first, first_q=stiffness * first, capacity=capacity,
                                 maximum_stable_force=None if peak is None else counterterm(model, peak, factor)["q"],
                                 q=response.get("q"), tangent=response.get("tangent"), direct=response.get("direct"), energy=response.get("energy"),
                                 dissipation=response.get("dissipation"), plastic_fraction=response.get("plastic_thickness_fraction"),
                                 status=("negative tangent" if response.get("tangent", 0.) < 0. else
                                         "response" if response else "no equilibrium on a stable/attainable branch"))
