#!/usr/bin/env python3
"""Task 05 — deterministic constitutive benchmark workloads (S235, H=0).

Generates the fixed input pools for the native C++ benchmark and classifies
every input with the independent modal backward-Euler reference
(verification.scientific_reference), so each workload provably activates its
intended constitutive regime before any timing happens.

Outputs (per workload) results/constitutive_performance/workloads/<name>.csv:
  P,exx,eyy,gamma                     committed preload step (applied before timing)
  T,exx,eyy,gamma,q_trial,plastic,sx,sy,txy   fixed-history trial input with
                                      reference trial q, plastic flag and stress
  S,exx,eyy,gamma,plastic,sx,sy,txy   accepted-increment history step with
                                      reference committed stress after the step
plus workloads.json with the regime coverage counts (workload_coverage.json
content).

Run from the repository root (pure stdlib):  python3 scripts/generate_constitutive_workloads.py
"""
import json
import math
import random
from pathlib import Path

from verification.scientific_reference import (
    modal_be_history, modal_be_step, constrained_3d_history, ps_elastic, modal_stiffnesses)
from verification.stock_replay import equivalent as q_of

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "constitutive_performance" / "workloads"

E, NU, FY = 210_000.0, 0.30, 235.0
SEED = 20261205
POOL = 512          # trial inputs per fixed-history workload
HISTORY = 96        # accepted increments in the mixed history


def committed_state(history):
    """Committed (stress, last strain, ep, alpha) after a modal-BE history."""
    stress, prev, ep, alpha = (0.0, 0.0, 0.0), (0.0, 0.0, 0.0), (0.0,) * 4, 0.0
    for step in modal_be_history(history, E, NU, FY):
        stress, prev = step["stress"], step["strain"]
        ep = step["ep"]
        alpha = step["alpha"]
    return stress, prev, ep, alpha


def trial(stress, prev_strain, strain):
    de = tuple(a - b for a, b in zip(strain, prev_strain))
    return tuple(s + e for s, e in zip(stress, ps_elastic(de, E, NU)))


def ref_for(preload, strain):
    """Reference returned stress for one trial step from the committed preload
    state: exact discrete modal BE step, plus the independent constrained 3D
    reference over preload+[strain]."""
    stress, prev, _, _ = committed_state(preload)
    be = modal_be_step(stress, prev, strain, E, NU, FY)["stress"]
    con = list(constrained_3d_history(list(preload) + [strain], E, NU, FY))[-1]["stress"]
    return be, con


def sample_pool(rng, preload, n, accept, sd=1.2e-3):
    """Rejection-sample n trial strains accepted by accept(q_trial, plastic)."""
    stress, prev, _, _ = committed_state(preload)
    rows = []
    guard = 0
    while len(rows) < n and guard < 2000 * n:
        guard += 1
        strain = (rng.gauss(0.0, sd), rng.gauss(0.0, sd), rng.gauss(0.0, sd))
        t = trial(stress, prev, strain)
        q = q_of(t)
        plastic = q > FY
        if accept(q / FY, plastic):
            be, con = ref_for(preload, strain)
            rows.append((strain, q, plastic, be, con))
    if len(rows) < n:
        raise RuntimeError(f"could not sample {n} accepted inputs (got {len(rows)})")
    return rows


def sample_band(rng, preload, n, lo, hi):
    """Sample n trial strains whose q_trial/fy lands uniformly in [lo, hi] by
    scaling a random direction to the target equivalent stress."""
    stress, prev, _, _ = committed_state(preload)
    rows = []
    for _ in range(n):
        d = (rng.gauss(0.0, 1.0), rng.gauss(0.0, 1.0), rng.gauss(0.0, 1.0))
        t_dir = ps_elastic(d, E, NU)
        q_dir = q_of(t_dir)
        if q_dir <= 0.0:
            continue
        target = FY * rng.uniform(lo, hi)
        strain = tuple(x * (target / q_dir) for x in d)
        t = trial(stress, prev, strain)
        q = q_of(t)
        be, con = ref_for(preload, strain)
        rows.append((strain, q, q > FY, be, con))
    if len(rows) < n:
        raise RuntimeError("band sampler failed")
    return rows


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rng = random.Random(SEED)
    a, b, _ = modal_stiffnesses(E, NU)
    preload_plastic = [(0.002, 0.0001, 0.0), (0.0026, 0.0004, 0.0003)]

    specs = {
        # A: elastic virgin response (trial inside the yield surface).
        "A_elastic_virgin": ([], "reject", (lambda r, p: not p and r < 0.90), 6e-4, None),
        # B: elastic response after committed plastic history.
        "B_elastic_after_plastic": (preload_plastic, "reject", (lambda r, p: not p and r < 1.0 - 1e-9), 3e-4, None),
        # C: plastic virgin response.
        "C_plastic_virgin": ([], "reject", (lambda r, p: p and r > 1.05), 1.2e-3, None),
        # D: plastic non-virgin response from a committed plastic history.
        "D_plastic_nonvirgin": (preload_plastic, "reject", (lambda r, p: p and r > 1.02), 8e-4, None),
        # E: nonproportional plastic response (flow-direction changes, combined
        #    normal/shear, sign reversals in tau_xy relative to the preload).
        "E_nonproportional_plastic": ([(0.002, 0.0, 0.0)], "band", None, None, (1.02, 2.5)),
        # F1/F2: near-yield transition, elastic and plastic side (exact q band).
        "F1_near_yield_elastic": ([], "band", None, None, (0.995, 1.0)),
        "F2_near_yield_plastic": ([], "band", None, None, (1.0001, 1.005)),
        # G: large overstress (numerical stress test, not a realistic history).
        "G_large_overstress": ([], "band", None, None, (3.0, 8.0)),
    }

    coverage = {}
    for name, (preload, mode, accept, sd, band) in specs.items():
        if mode == "band":
            # E keeps alternating sign directions; F/G use gaussian directions.
            if name == "E_nonproportional_plastic":
                stress, prev, _, _ = committed_state(preload)
                rows = []
                while len(rows) < POOL:
                    d = (rng.choice((-1.0, 1.0)) * rng.uniform(0.4, 1.6),
                         rng.choice((-1.0, 1.0)) * rng.uniform(0.4, 1.6),
                         rng.choice((-1.0, 1.0)) * rng.uniform(0.4, 1.6))
                    t_dir = ps_elastic(d, E, NU)
                    q_dir = q_of(t_dir)
                    if q_dir <= 0.0:
                        continue
                    target = FY * rng.uniform(*band)
                    strain = tuple(x * (target / q_dir) for x in d)
                    t = trial(stress, prev, strain)
                    q = q_of(t)
                    be, con = ref_for(preload, strain)
                    rows.append((strain, q, q > FY, be, con))
            else:
                rows = sample_band(rng, preload, POOL, *band)
        else:
            rows = sample_pool(rng, preload, POOL, accept, sd)
        path = OUT / f"{name}.csv"
        with path.open("w", encoding="utf-8", newline="") as f:
            f.write("# P=preload(commit) T=trial input; q_trial/plastic/ref stress from modal BE reference\n")
            for s in preload:
                f.write(f"P,{s[0]:.17g},{s[1]:.17g},{s[2]:.17g}\n")
            for strain, q, plastic, be, con in rows:
                f.write(f"T,{strain[0]:.17g},{strain[1]:.17g},{strain[2]:.17g},{q:.17g},"
                        f"{int(plastic)},{be[0]:.17g},{be[1]:.17g},{be[2]:.17g},"
                        f"{con[0]:.17g},{con[1]:.17g},{con[2]:.17g}\n")
        coverage[name] = {
            "kind": "fixed_history_trial", "preload_steps": len(preload),
            "trial_inputs": len(rows),
            "elastic_trials": sum(1 for r in rows if not r[2]),
            "plastic_trials": sum(1 for r in rows if r[2]),
            "min_q_trial_over_fy": min(r[1] / FY for r in rows),
            "max_q_trial_over_fy": max(r[1] / FY for r in rows),
        }

    # H: mixed accepted-increment history (elastic, plastic, unloading,
    # reversal, renewed yielding), verified regime-by-regime on the reference.
    history = []
    acc = (0.0, 0.0, 0.0)
    seg = 0
    while len(history) < HISTORY:
        # Segment plan: elastic ramp, plastic push, unload, reversal, re-yield.
        mode = (seg // 24) % 5
        if mode == 0:      # elastic
            de = (rng.uniform(0.2e-4, 1.5e-4), rng.uniform(-0.5e-4, 0.5e-4), rng.uniform(-0.5e-4, 0.5e-4))
        elif mode == 1:    # plastic push
            de = (rng.uniform(1.5e-4, 4e-4), rng.uniform(-1e-4, 1e-4), rng.uniform(-1e-4, 1e-4))
        elif mode == 2:    # unloading
            de = (-rng.uniform(1e-4, 3e-4), rng.uniform(-0.5e-4, 0.5e-4), 0.0)
        elif mode == 3:    # reversal with shear
            de = (rng.uniform(-3e-4, -1e-4), rng.uniform(-1e-4, 1e-4), rng.choice((-1.0, 1.0)) * rng.uniform(1e-4, 3e-4))
        else:              # renewed yielding, combined normal/shear
            de = (rng.uniform(1e-4, 3.5e-4), rng.uniform(-1e-4, 1e-4), rng.choice((-1.0, 1.0)) * rng.uniform(0.5e-4, 2.5e-4))
        acc = tuple(x + d for x, d in zip(acc, de))
        history.append(acc)
        seg += 1
    ref_steps = list(modal_be_history(history, E, NU, FY))
    con_steps = list(constrained_3d_history(history, E, NU, FY))
    path = OUT / "H_mixed_history.csv"
    with path.open("w", encoding="utf-8", newline="") as f:
        f.write("# S=accepted-increment history step; plastic/ref committed stress from modal BE reference\n")
        for strain, step, con in zip(history, ref_steps, con_steps):
            f.write(f"S,{strain[0]:.17g},{strain[1]:.17g},{strain[2]:.17g},{int(step['plastic'])},"
                    f"{step['stress'][0]:.17g},{step['stress'][1]:.17g},{step['stress'][2]:.17g},"
                    f"{con['stress'][0]:.17g},{con['stress'][1]:.17g},{con['stress'][2]:.17g}\n")
    n_el = sum(1 for s in ref_steps if not s["plastic"])
    n_pl = len(ref_steps) - n_el
    # Regime transitions in H.
    transitions = sum(1 for i in range(1, len(ref_steps)) if ref_steps[i]["plastic"] != ref_steps[i - 1]["plastic"])
    coverage["H_mixed_history"] = {
        "kind": "accepted_increment_history", "preload_steps": 0,
        "accepted_increments": len(history), "history_steps": len(history),
        "elastic_trials": n_el, "plastic_trials": n_pl,
        "elastic_plastic_transitions": transitions,
        "max_q_trial_over_fy": max(s["q_trial"] / FY for s in ref_steps),
    }
    if n_el < 10 or n_pl < 30 or transitions < 3:
        raise RuntimeError(f"H history does not cover the intended regimes: {coverage['H_mixed_history']}")

    meta = {
        "seed": SEED, "material": {"E_MPa": E, "nu": NU, "fy_MPa": FY, "H_MPa": 0.0},
        "conventions": "strain=(exx,eyy,gamma_xy) engineering shear; stress=(sxx,syy,tau_xy); N,mm,MPa",
        "classification": "modal BE reference (verification/scientific_reference.modal_be_history); "
                          "H also carries the independent constrained-3D reference stress (last 3 columns)",
        "pool_size": POOL, "history_steps": HISTORY,
        "workloads": coverage,
    }
    (OUT / "workloads.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk != "kind"} for k, v in coverage.items()}, indent=1))
    print(f"wrote {len(coverage)} workloads to {OUT}")


if __name__ == "__main__":
    main()
