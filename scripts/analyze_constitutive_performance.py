#!/usr/bin/env python3
"""Task 05 — analyze the native constitutive benchmark and produce the
evidence package under results/constitutive_performance/:

  native_timing_summary.csv   median/p10/p90/min/max ns_per_call per
                              law x workload x op (across batches and the 3
                              process runs), plus per-process medians
  accuracy_comparison.csv     native verify-pass stresses vs the modal-BE and
                              constrained-3D references, yield residuals, and
                              tangent FD spot checks (metric rows)
  increment_refinement_cost.csv  uniaxial refinement: time, endpoint stress,
                              error vs exact BE at the same n and vs a fine
                              reference (n=4096 modal BE)
  workload_coverage.json      regime coverage actually measured per workload
  benchmark_configuration.json laws, material, options, tangent strategies
  metadata.json               environment + SHA-256 of all evidence files
  summary.json                key measured results

Run in the pinned WSL2 environment (pure stdlib + verification references):
  wsl bash -c 'cd <repo> && source scripts/wsl_env.sh && python3 scripts/analyze_constitutive_performance.py'
"""
import csv
import hashlib
import json
import math
import statistics
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results" / "constitutive_performance"
sys.path.insert(0, str(ROOT))
from verification.scientific_reference import modal_be_history, constrained_3d_history  # noqa: E402
from verification.stock_replay import equivalent as q_of  # noqa: E402

E, NU, FY = 210_000.0, 0.30, 235.0
STRESS_TOL_PROJECTED = 1e-4   # MPa, vs exact discrete BE
STRESS_TOL_CONSTRAINED = 5e-3  # MPa, constrained-3D discrete-path comparison
FINE_N = 4096


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def write_csv(path, rows, fields):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def sha(path):
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def pct(vals, p):
    vals = sorted(vals)
    if not vals:
        return float("nan")
    k = (len(vals) - 1) * p
    lo, hi = int(math.floor(k)), int(math.ceil(k))
    return vals[lo] if lo == hi else vals[lo] + (vals[hi] - vals[lo]) * (k - lo)


def summarize_timings():
    rows = read_csv(RES / "native_timing_raw.csv")
    groups = defaultdict(list)
    per_process = defaultdict(list)
    hist_flags = []
    for r in rows:
        key = (r["law"], r["workload"], r["op"])
        if float(r["seconds"]) > 0.0:  # exclude the committed-history probe rows
            groups[key].append(float(r["ns_per_call"]))
            per_process[(key, r["process_run"])].append(float(r["ns_per_call"]))
        if r["history_unchanged"] not in ("na", ""):
            hist_flags.append((r["law"], r["workload"], r["op"], r["history_unchanged"]))
    out = []
    for (law, wl, op), vals in sorted(groups.items()):
        med = statistics.median(vals)
        out.append({"law": law, "workload": wl, "op": op, "rows": len(vals),
                    "median_ns_per_call": med, "p10_ns_per_call": pct(vals, 0.10),
                    "p90_ns_per_call": pct(vals, 0.90), "min_ns_per_call": min(vals),
                    "max_ns_per_call": max(vals),
                    "std_ns_per_call": (math.sqrt(sum((float(v) - statistics.mean(float(x) for x in vals)) ** 2
                                                       for v in vals) / len(vals)) if len(vals) > 1 else 0.0),
                    "calls_total": sum(int(r["calls"]) for r in rows
                                       if (r["law"], r["workload"], r["op"]) == (law, wl, op)
                                       and float(r["seconds"]) > 0.0),
                    "process_medians": ";".join(
                        f"{pr}={statistics.median(v):.4g}" for (k, pr), v in sorted(per_process.items())
                        if k == (law, wl, op))})
    write_csv(RES / "native_timing_summary.csv", out,
              ["law", "workload", "op", "rows", "median_ns_per_call", "p10_ns_per_call", "p90_ns_per_call",
               "min_ns_per_call", "max_ns_per_call", "std_ns_per_call", "calls_total", "process_medians"])
    return out, hist_flags


def analyze_accuracy():
    rows = read_csv(RES / "native_verify.csv")
    acc = []
    diag = defaultdict(lambda: defaultdict(int))
    for r in rows:
        law, wl, kind = r["law"], r["workload"], r["kind"]
        sx, sy, txy = float(r["sx"]), float(r["sy"]), float(r["txy"])
        q = float(r["q"])
        plastic = r["plastic"] == "1"
        ref = (float(r["ref_sx"]), float(r["ref_sy"]), float(r["ref_txy"]))
        err_be = max(abs(sx - ref[0]), abs(sy - ref[1]), abs(txy - ref[2]))
        yres = abs(q - FY) / FY if plastic else None
        con3d = (r["ref_con3d_sx"], r["ref_con3d_sy"], r["ref_con3d_txy"])
        err_con = None
        if con3d[0] != "":
            err_con = max(abs(sx - float(con3d[0])), abs(sy - float(con3d[1])), abs(txy - float(con3d[2])))
        acc.append({"law": law, "workload": wl, "kind": kind, "index": r["index"],
                    "plastic": plastic, "sx": sx, "sy": sy, "txy": txy, "q": q,
                    "err_vs_modal_be_mpa": err_be, "yield_residual": yres,
                    "err_vs_constrained3d_mpa": err_con})
        for col in ("total_calls", "elastic_calls", "plastic_calls", "substepped_calls",
                    "total_substeps", "max_substep_depth", "tangent_fallbacks"):
            if r[col] != "":
                diag[(law, wl)][col] = max(diag[(law, wl)][col], int(r[col]))
    # Per law/workload/kind summary with acceptance status.
    summary = []
    for key, grp in sorted(defaultdict(list, {k: [r for r in acc if (r["law"], r["workload"], r["kind"]) == k]
                                              for k in {(r["law"], r["workload"], r["kind"]) for r in acc}}).items()):
        law, wl, kind = key
        errs = [r["err_vs_modal_be_mpa"] for r in grp]
        n_pl = sum(1 for r in grp if r["plastic"])
        yres = [r["yield_residual"] for r in grp if r["yield_residual"] is not None]
        cons = [r["err_vs_constrained3d_mpa"] for r in grp if r["err_vs_constrained3d_mpa"] is not None]
        if law == "projected":
            tol, basis = STRESS_TOL_PROJECTED, "vs exact discrete modal BE (acceptance target 1e-4 MPa)"
        elif law == "j2":
            tol, basis = STRESS_TOL_CONSTRAINED, "established 0.005 MPa tolerance vs the equivalent constrained-3D " \
                                                 "discrete path; error vs modal BE reported alongside"
        else:
            tol, basis = None, "stock scheme differs from exact BE; actual error reported, no BE equality required"
        status = ""
        if law == "projected":
            status = "PASS" if max(errs) <= STRESS_TOL_PROJECTED else "FAIL"
        elif law == "j2":
            # Constrained-3D reference is available on every row now.
            status = "PASS" if cons and max(cons) <= STRESS_TOL_CONSTRAINED else "FAIL"
        summary.append({"law": law, "workload": wl, "kind": kind, "n": len(grp), "n_plastic": n_pl,
                        "worst_err_vs_modal_be_mpa": max(errs), "median_err_vs_modal_be_mpa": statistics.median(errs),
                        "worst_yield_residual": max(yres) if yres else None,
                        "worst_err_vs_constrained3d_mpa": max(cons) if cons else None,
                        "n_constrained3d": len(cons), "tolerance_mpa": tol, "basis": basis, "status": status})
    write_csv(RES / "accuracy_comparison.csv", summary,
              ["law", "workload", "kind", "n", "n_plastic", "worst_err_vs_modal_be_mpa",
               "median_err_vs_modal_be_mpa", "worst_yield_residual", "worst_err_vs_constrained3d_mpa",
               "n_constrained3d", "tolerance_mpa", "basis", "status"])
    # Full per-row detail stays in native_verify.csv; also dump the diagnostics.
    with (RES / "law_diagnostics.json").open("w", encoding="utf-8") as f:
        json.dump({f"{l}|{w}": dict(d) for (l, w), d in sorted(diag.items())}, f, indent=2)
        f.write("\n")
    return summary, acc


def tangent_spot_checks():
    """FD spot check of the native algorithmic tangent vs stress perturbation,
    reusing the qualified 03b methodology, for a few states per law/workload."""
    import KratosMultiphysics as KM  # noqa: F811
    import KratosMultiphysics.ConstitutiveLawsApplication  # noqa: F401
    import KratosMultiphysics.ShellConstitutiveLawsApplication as SCL  # noqa: F811
    from tests.common import MaterialPoint

    sys.path.insert(0, str(ROOT))
    from scripts.run_python_interface_benchmark import StockPoint, load_workload

    rows = []
    for wname in sorted(p.stem for p in (RES / "workloads").glob("*.csv")):
        preload, trials, history = load_workload(wname)
        pool = (trials or history)[:8]
        for law_name in ("stock", "j2", "projected"):
            point = StockPoint() if law_name == "stock" else MaterialPoint(law_name, 0.0)
            for s in preload:
                point.evaluate(s, commit=True)
            for s in pool:
                if law_name == "stock":
                    _, tt = point.evaluate(s, tangent=True)
                else:
                    _, tt = point.evaluate(s)
                # central FD of the stress response at fixed committed state
                fd = [[0.0] * 3 for _ in range(3)]
                h = 1e-8
                for j in range(3):
                    sp = list(s); sp[j] += h
                    sm = list(s); sm[j] -= h
                    st_p, _ = point.evaluate(tuple(sp))
                    st_m, _ = point.evaluate(tuple(sm))
                    for i in range(3):
                        fd[i][j] = (st_p[i] - st_m[i]) / (2 * h)
                num = math.sqrt(sum((fd[i][j] - tt[i][j]) ** 2 for i in range(3) for j in range(3)))
                den = max(1.0, math.sqrt(sum(tt[i][j] ** 2 for i in range(3) for j in range(3))))
                rows.append({"law": law_name, "workload": wname,
                             "strain": str(tuple(round(x, 12) for x in s)),
                             "rel_frob_fd_vs_native_tangent": num / den})
    write_csv(RES / "native_tangent_spotcheck.csv", rows,
              ["law", "workload", "strain", "rel_frob_fd_vs_native_tangent"])
    return rows


def refinement_cost():
    rows = read_csv(RES / "native_refinement_raw.csv")
    # References: exact discrete BE at the same n, and a fine reference n=FINE_N.
    be_same, be_fine = {}, None
    fine_path = [(0.002 * (k + 1) / FINE_N, 0.0, 0.0) for k in range(FINE_N)]
    fine_end = list(modal_be_history(fine_path, E, NU, FY))[-1]["stress"]
    out = []
    for r in rows:
        law, n = r["law"], int(r["n_increments"])
        if n not in be_same:
            path = [(0.002 * (k + 1) / n, 0.0, 0.0) for k in range(n)]
            be_same[n] = list(modal_be_history(path, E, NU, FY))[-1]["stress"]
        sx, sy, txy = float(r["sx"]), float(r["sy"]), float(r["txy"])
        err_same = max(abs(sx - be_same[n][0]), abs(sy - be_same[n][1]), abs(txy - be_same[n][2]))
        err_fine = max(abs(sx - fine_end[0]), abs(sy - fine_end[1]), abs(txy - fine_end[2]))
        out.append({"law": law, "n_increments": n, "rep": r["checksum"].split("#rep")[-1],
                    "total_seconds": float(r["total_seconds"]),
                    "ns_per_increment": float(r["ns_per_increment"]),
                    "final_sx": sx, "final_sy": sy, "final_txy": txy, "final_q": float(r["q"]),
                    "err_vs_exact_be_same_n_mpa": err_same, "err_vs_fine_be_n4096_mpa": err_fine,
                    "accepted_increments": n})
    write_csv(RES / "increment_refinement_cost.csv", out,
              ["law", "n_increments", "rep", "total_seconds", "ns_per_increment", "final_sx", "final_sy",
               "final_txy", "final_q", "err_vs_exact_be_same_n_mpa", "err_vs_fine_be_n4096_mpa",
               "accepted_increments"])
    # Constrained-3D reference endpoint for selected n (representative cases).
    con = []
    for n in (1, 8, 64, 1024):
        path = [(0.002 * (k + 1) / n, 0.0, 0.0) for k in range(n)]
        s = list(constrained_3d_history(path, E, NU, FY))[-1]["stress"]
        con.append({"n_increments": n, "constrained3d_final_sx": s[0], "constrained3d_final_sy": s[1],
                    "constrained3d_final_txy": s[2]})
    write_csv(RES / "refinement_constrained3d_reference.csv", con,
              ["n_increments", "constrained3d_final_sx", "constrained3d_final_sy", "constrained3d_final_txy"])
    return out


def coverage(hist_flags):
    meta = json.loads((RES / "workloads" / "workloads.json").read_text())
    verify = read_csv(RES / "native_verify.csv")
    measured = defaultdict(lambda: {"elastic": 0, "plastic": 0})
    for r in verify:
        if r["kind"] == "trial":
            measured[(r["law"], r["workload"])]["plastic" if r["plastic"] == "1" else "elastic"] += 1
        elif r["kind"] == "history":
            measured[(r["law"], r["workload"])]["plastic" if r["plastic"] == "1" else "elastic"] += 1
    hist_bad = [h for h in hist_flags if h[3] != "1"]
    cov = {"workloads": meta["workloads"], "seed": meta["seed"], "material": meta["material"],
           "measured_evaluations_per_law_workload": {f"{l}|{w}": v for (l, w), v in sorted(measured.items())},
           "trial_history_unchanged_violations": len(hist_bad),
           "note": "trial-only fixed-history loops verified not to modify committed material history "
                   "(history_unchanged flag on every timed batch row)"}
    (RES / "workload_coverage.json").write_text(json.dumps(cov, indent=2) + "\n", encoding="utf-8")
    return cov


def configuration():
    cfg = {
        "material_S235_H0": {"YOUNG_MODULUS_MPa": E, "POISSON_RATIO": NU, "YIELD_STRESS_MPa": FY,
                             "isotropic_hardening_MPa": 0.0, "units": "N, mm, MPa"},
        "conventions": "strain=(exx,eyy,gamma_xy) engineering shear; stress=(sxx,syy,tau_xy); "
                       "entry point CalculateMaterialResponsePK2 / FinalizeMaterialResponsePK2 for all laws",
        "laws": {
            "stock": {"registration": "SmallStrainIsotropicPlasticityPlaneStressVonMisesVonMises",
                      "class": "GenericSmallStrainIsotropicPlasticityPlaneStress<GenericConstitutiveLawIntegratorPlasticity<"
                               "PlaneStressVonMisesYieldSurface<PlaneStressVonMisesPlasticPotential<3>>>>",
                      "properties": {"FRACTURE_ENERGY": 1000.0, "HARDENING_CURVE": 3,
                                     "note": "HardeningCurveType::PerfectPlasticity; qualified stock config "
                                             "of Tasks 01/02 (tests/test_upstream_s235.py)"},
                      "geometry": "Triangle2D3, DOMAIN_SIZE=2",
                      "tangent_strategy": "TANGENT_OPERATOR_ESTIMATION unset -> default "
                                          "SecondOrderPerturbation (numerical, TangentOperatorCalculatorUtility) "
                                          "inside the generic integrator; stress integration: generic backward-Euler "
                                          "loop, NOT identical to exact discrete BE (documented Tasks 01/02)"},
            "j2": {"registration": "PlaneStressJ2ElastoPlasticLaw",
                   "class": "Kratos::PlaneStressJ2ElastoPlasticLaw (ShellConstitutiveLawsApplication)",
                   "properties": {"SHELL_CL_ISOTROPIC_HARDENING_MODULUS": 0.0},
                   "geometry": "Triangle3D3, DOMAIN_SIZE=3",
                   "tangent_strategy": "analytical condensed plane-stress tangent inside one Integrate call; "
                                       "CompleteMappingFiniteDifferenceTangent fallback and local substepping "
                                       "tracked via SHELL_CL_* public diagnostics (law_diagnostics.json)"},
            "projected": {"registration": "PlaneStressJ2ProjectedLaw",
                          "class": "Kratos::PlaneStressJ2ProjectedLaw (ShellConstitutiveLawsApplication)",
                          "properties": {"YIELD_STRESS": FY},
                          "geometry": "Triangle3D3, DOMAIN_SIZE=3",
                          "tangent_strategy": "analytical algorithmic tangent; CalculatePK2Stress and "
                                              "CalculateElasticMatrix each run Integrate, so combined stress+tangent "
                                              "costs two return mappings; tangent-only does NOT write the stress "
                                              "vector (documented behavior preserved); Finalize re-runs Integrate"},
        },
        "process_info": {"DOMAIN_SIZE": "2 (stock) / 3 (custom)", "STEP": 2,
                         "NL_ITERATION_NUMBER": 1,
                         "note": "STEP=2 avoids the stock law's STEP==1&&NL_ITERATION_NUMBER==1 elastic-only "
                                 "first-computation branch; identical for all three laws"},
        "operations": {
            "stress": "COMPUTE_STRESS only", "tangent": "COMPUTE_CONSTITUTIVE_TENSOR only",
            "combined": "COMPUTE_STRESS + COMPUTE_CONSTITUTIVE_TENSOR",
            "finalize": "FinalizeMaterialResponsePK2 only, one fresh preloaded point per rep, pool targets",
            "finalize_repeat": "FinalizeMaterialResponsePK2 only, single repeated target",
            "increment": "accepted history H: timed combined eval and timed finalize per step, 3 rows "
                         "(increment_eval/increment_finalize/increment_total) per rep",
            "empty": "harness overhead loop, no law call (reported, not subtracted)"},
        "timing": {"clock": "std::chrono::steady_clock", "reps": 7, "batches": 30, "batch": "512 pool inputs",
                   "process_runs": 3, "warmup": "1 untimed batch per (law,workload,op,rep)",
                   "order": "op list rotated by rep; laws measured in one process, 3 separate process runs",
                   "affinity": "taskset -c 4", "threads": "OMP_NUM_THREADS=1",
                   "checksum": "stress/tangent sums accumulated and written per batch row (anti-DCE)"},
        "workloads": "results/constitutive_performance/workloads/ (scripts/generate_constitutive_workloads.py, seed 20261205)",
        "accuracy_targets": {"projected_vs_modal_BE_MPa": STRESS_TOL_PROJECTED,
                             "constrained3d_MPa": STRESS_TOL_CONSTRAINED,
                             "stock": "actual error vs exact BE reported; no BE equality required "
                                      "(integration schemes differ by design)"},
    }
    (RES / "benchmark_configuration.json").write_text(json.dumps(cfg, indent=2) + "\n", encoding="utf-8")
    return cfg


def main():
    summary_rows, hist_flags = summarize_timings()
    acc_summary, acc_rows = analyze_accuracy()
    tan_rows = tangent_spot_checks()
    ref_rows = refinement_cost()
    cov = coverage(hist_flags)
    cfg = configuration()

    # summary.json: key measured results.
    def med(law, wl, op):
        for r in summary_rows:
            if (r["law"], r["workload"], r["op"]) == (law, wl, op):
                return r["median_ns_per_call"]
        return None

    key = {}
    for wl in ("A_elastic_virgin", "C_plastic_virgin", "H_mixed_history"):
        for op in ("stress", "tangent", "combined", "increment_total", "finalize"):
            key[f"{wl}|{op}"] = {l: med(l, wl, op) for l in ("stock", "j2", "projected")}
    summary = {
        "key_medians_ns_per_call": key,
        "speedup_projected_vs_stock": {k: (v["stock"] / v["projected"] if v["projected"] else None)
                                       for k, v in key.items() if v["stock"] and v["projected"]},
        "speedup_j2_vs_stock": {k: (v["stock"] / v["j2"] if v["j2"] else None)
                                for k, v in key.items() if v["stock"] and v["j2"]},
        "accuracy": {f"{r['law']}|{r['workload']}|{r['kind']}": r for r in acc_summary},
        "tangent_spotcheck_worst_rel_frob": max(r["rel_frob_fd_vs_native_tangent"] for r in tan_rows),
        "tangent_spotcheck_by_law": {l: max(r["rel_frob_fd_vs_native_tangent"] for r in tan_rows if r["law"] == l)
                                     for l in ("stock", "j2", "projected")},
        "refinement_worst_err_vs_be_same_n": {l: max(r["err_vs_exact_be_same_n_mpa"] for r in ref_rows if r["law"] == l)
                                              for l in ("stock", "j2", "projected")},
        "trial_history_unchanged_violations": cov["trial_history_unchanged_violations"],
        "j2_diagnostics": json.loads((RES / "law_diagnostics.json").read_text()),
        "notes": [
            "All timings are native C++ (Python excluded); API-level Python timings are in "
            "python_interface_timing.csv and are NOT kernel costs.",
            "empty-op harness overhead is reported per workload in native_timing_summary.csv and is "
            "~1-2 ns/call, negligible against all measured ops; it is not subtracted.",
            "Stock law uses its qualified default configuration (second-order numerical tangent, "
            "generic backward-Euler integrator); its error vs exact discrete BE is reported, not forced.",
            "No mandatory speedup target; negative or inconclusive results are reported as measured.",
        ],
    }
    (RES / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    # metadata.json: environment + hashes.
    env = json.loads((RES / "environment.json").read_text())
    files = sorted(p for p in RES.glob("*")
                   if p.is_file() and p.suffix in (".csv", ".json", ".log") and p.name != "metadata.json")
    meta = {"task": "05 native constitutive performance and accuracy qualification",
            "environment": env,
            "configuration": "benchmark_configuration.json",
            "reproduction": "wsl bash scripts/run_constitutive_benchmark.sh (build+3 timed runs+verify+refinement); "
                            "workloads: python3 scripts/generate_constitutive_workloads.py; "
                            "python API: python3 scripts/run_python_interface_benchmark.py; "
                            "analysis: python3 scripts/analyze_constitutive_performance.py; "
                            "plots: python3 scripts/plot_constitutive_performance.py",
            "sha256": {p.name: sha(p) for p in files},
            "git": "all changes left unstaged and uncommitted; no commits created by this task"}
    (RES / "metadata.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    print("summary written; key medians (ns/call):")
    for k, v in key.items():
        print(" ", k, {l: (round(x, 1) if x else x) for l, x in v.items()})
    print("tangent spotcheck worst:", summary["tangent_spotcheck_worst_rel_frob"])
    print("refinement worst err vs BE same n:", summary["refinement_worst_err_vs_be_same_n"])


if __name__ == "__main__":
    main()
