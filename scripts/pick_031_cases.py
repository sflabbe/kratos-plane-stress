"""Offline case picker for 03b.1: evaluate random-history seeds and tangent
state candidates with the pure-Python modal BE reference (no Kratos needed)."""
import math
import random

E, NU, FY = 210000.0, 0.3, 235.0
G = E / (2 * (1 + NU))


def elastic(de):
    x, y, g = de
    c = E / (1 - NU * NU)
    return (c * (x + NU * y), c * (y + NU * x), G * g)


def q_of(s):
    x, y, t = s
    return math.sqrt(x * x - x * y + y * y + 3 * t * t)


def grad(s):
    q = q_of(s)
    return ((s[0] - 0.5 * s[1]) / q, (s[1] - 0.5 * s[0]) / q, 3 * s[2] / q)


def be_step(sig, prev, eps):
    trial = tuple(s + e for s, e in zip(sig, elastic(tuple(x - y for x, y in zip(eps, prev)))))
    qt = q_of(trial)
    if qt <= FY:
        return {"stress": trial, "qt": qt, "plastic": False}
    a, b = E / (3 * (1 - NU)), E / (1 + NU)
    m, d, t = (trial[0] + trial[1]) / 2, (trial[0] - trial[1]) / 2, trial[2]
    r = qt / FY
    lo, hi = (r - 1) / b, (r - 1) / a
    for _ in range(200):
        k = 0.5 * (lo + hi)
        v = (m / (1 + a * k)) ** 2 + 3 * (d * d + t * t) / (1 + b * k) ** 2
        if v > FY * FY:
            lo = k
        else:
            hi = k
    k = 0.5 * (lo + hi)
    rm, rb = 1 / (1 + a * k), 1 / (1 + b * k)
    m, d, t = m * rm, d * rb, t * rb
    return {"stress": (m + d, m - d, t), "qt": qt, "plastic": True}


def coverage(history):
    sig, prev = (0., 0., 0.), (0., 0., 0.)
    plas = trans = 0
    last = False
    prev_flow = None
    max_angle = max_qt = 0.0
    for eps in history:
        st = be_step(sig, prev, eps)
        sig, prev = st["stress"], eps
        max_qt = max(max_qt, st["qt"])
        if st["plastic"]:
            plas += 1
            f = grad(st["stress"])
            if prev_flow:
                c = max(-1., min(1., sum(x * y for x, y in zip(f, prev_flow))))
                max_angle = max(max_angle, math.degrees(math.acos(c)))
            prev_flow = f
        if st["plastic"] != last:
            trans += 1
        last = st["plastic"]
    return plas, trans, round(max_angle, 2), round(max_qt, 1)


for seed in range(20261202, 20261212):
    for n, hr in ((80, 0.004), (100, 0.006)):
        rng = random.Random(seed)
        hist = [(rng.uniform(-hr, hr), rng.uniform(-hr, hr), rng.uniform(-hr, hr)) for _ in range(n)]
        print(f"seed={seed} n={n} range={hr}: plastic,transitions,max_angle,max_qtrial =", coverage(hist))

print()
# candidate plastic nonproportional tangent states: history + eval strain
candidates = [
    ([(0.002, 0.0, 0.0), (0.0026, 0.0008, 0.0008)], (0.0022, 0.0020, 0.0026)),
    ([(0.002, 0.0, 0.0), (0.0016, 0.0018, 0.0025)], (0.0024, 0.0010, 0.0030)),
    ([(0.002, 0.0, 0.0), (0.0028, -0.0004, 0.0012)], (0.0024, 0.0016, 0.0028)),
    ([(0.002, 0.0, 0.0), (0.0010, 0.0024, 0.0020)], (0.0018, 0.0020, 0.0016)),
]
for hist, ev in candidates:
    sig, prev = (0., 0., 0.), (0., 0., 0.)
    steps = []
    for eps in hist:
        st = be_step(sig, prev, eps)
        steps.append(st)
        sig, prev = st["stress"], eps
    ev_st = be_step(sig, prev, ev)
    angle = None
    if ev_st["plastic"] and steps[-1]["plastic"]:
        c = max(-1., min(1., sum(x * y for x, y in zip(grad(ev_st["stress"]), grad(steps[-1]["stress"])))))
        angle = round(math.degrees(math.acos(c)), 3)
    print(f"hist={hist} eval={ev}: eval_plastic={ev_st['plastic']} q_trial={ev_st['qt']:.2f} "
          f"q_final={q_of(ev_st['stress']):.4f} angle_vs_prev_plastic={angle}")
