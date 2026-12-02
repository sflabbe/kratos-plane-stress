#!/usr/bin/env python3
"""Task 05b — analyze the corrected benchmark + contract evidence and produce
the deliverables under results/constitutive_optimization/:

  numerical_regression.csv     verify-pass stresses/observables: optimized vs
                               baseline (bitwise diff), vs the independent modal
                               backward-Euler reference and the constrained-3D
                               reference (acceptance tolerances), plus the
                               Python response dumps and the native initial-state
                               probe diffs (max abs / bitwise counts)
  response_contract_checks.csv one row per contract check with PASS/FAIL
  performance_comparison.csv   per law x workload x op: baseline and optimized
                               median/p10/p90/std/min/max ns_per_call, speedup,
                               per-process medians, clock overhead
  summary.json                 key measured results
  metadata.json                environment, source/binary/workload hashes

Run in the pinned WSL2 environment:
  wsl bash -c 'cd <repo> && source scripts/wsl_env.sh && \
      python3 scripts/analyze_constitutive_optimization.py'
Pure stdlib + verification references.
"""
import csv
import hashlib
import json
import math
import os
import platform
import re
import statistics
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results" / "constitutive_optimization"
BASE = RES / "baseline"
OPT = RES / "optimized"
sys.path.insert(0, str(ROOT))

E, NU, FY = 210_000.0, 0.30, 235.0
STRESS_TOL_PROJECTED = 1e-4   # MPa vs exact discrete modal BE (Task 05 acceptance)
STRESS_TOL_CONSTRAINED = 5e-3  # MPa vs constrained-3D discrete path
PIN = "96bad120e292818e24589cb5edc5a1237c89c550"


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def write_csv(path, rows, fields):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def sha_raw(path):
    """Raw SHA-256 for binaries (no newline normalization)."""
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def pct(vals, p):
    vals = sorted(vals)
    if not vals:
        return float("nan")
    k = (len(vals) - 1) * p
    lo, hi = int(math.floor(k)), int(math.ceil(k))
    return vals[lo] if lo == hi else vals[lo] + (vals[hi] - vals[lo]) * (k - lo)


def run(cmd):
    try:
        return subprocess.run(cmd, capture_output=True, text=True, timeout=60).stdout.strip()
    except Exception as e:  # noqa: BLE001
        return f"unavailable: {e}"


# ---------------------------------------------------------------- timings
def summarize_timings():
    rows = []
    for impl, d in (("baseline", BASE), ("optimized", OPT)):
        for r in read_csv(d / "timing_raw.csv"):
            r2 = dict(r)
            r2["impl"] = impl
            rows.append(r2)
    groups = defaultdict(list)
    per_process = defaultdict(list)
    for r in rows:
        key = (r["law"], r["workload"], r["op"])
        if float(r["seconds"]) > 0.0:
            groups[(r["impl"],) + key].append(float(r["ns_per_call"]))
            per_process[(r["impl"],) + key + (r["process_run"],)].append(float(r["ns_per_call"]))
    out = []
    keys = sorted({k[1:] for k in groups})
    for key in keys:
        law, wl, op = key
        rec = {"law": law, "workload": wl, "op": op}
        for impl in ("baseline", "optimized"):
            vals = groups.get((impl,) + key, [])
            if vals:
                rec[f"{impl}_median_ns"] = statistics.median(vals)
                rec[f"{impl}_p10_ns"] = pct(vals, 0.10)
                rec[f"{impl}_p90_ns"] = pct(vals, 0.90)
                rec[f"{impl}_min_ns"] = min(vals)
                rec[f"{impl}_max_ns"] = max(vals)
                rec[f"{impl}_std_ns"] = statistics.pstdev(vals) if len(vals) > 1 else 0.0
                rec[f"{impl}_rows"] = len(vals)
                rec[f"{impl}_process_medians"] = ";".join(
                    f"{k[3]}={statistics.median(v):.6g}" for k, v in sorted(per_process.items()) if k[:3] == (impl,) + key)
            else:
                rec[f"{impl}_rows"] = 0
        if rec.get("baseline_rows") and rec.get("optimized_rows"):
            b, o = rec["baseline_median_ns"], rec["optimized_median_ns"]
            rec["speedup_median"] = b / o if o else float("nan")
        out.append(rec)
    write_csv(RES / "performance_comparison.csv", out,
              ["law", "workload", "op",
               "baseline_rows", "baseline_median_ns", "baseline_p10_ns", "baseline_p90_ns",
               "baseline_min_ns", "baseline_max_ns", "baseline_std_ns", "baseline_process_medians",
               "optimized_rows", "optimized_median_ns", "optimized_p10_ns", "optimized_p90_ns",
               "optimized_min_ns", "optimized_max_ns", "optimized_std_ns", "optimized_process_medians",
               "speedup_median"])
    return out


# ------------------------------------------------------- numerical regression
def verify_regression():
    """Compare the untimed verify passes: optimized vs baseline bitwise, and
    both vs the independent references carried in the workload files."""
    b = {(r["law"], r["workload"], r["kind"], r["index"]): r for r in read_csv(BASE / "verify_run1.csv")}
    o = {(r["law"], r["workload"], r["kind"], r["index"]): r for r in read_csv(OPT / "verify_run1.csv")}
    assert set(b) == set(o), "verify key mismatch"
    rows = []
    bitwise = 0
    total = 0
    worst = {"vs_baseline": 0.0, "vs_modal_be": 0.0, "vs_con3d": 0.0}
    for key in sorted(b):
        rb, ro = b[key], o[key]
        cols = ["sx", "sy", "txy", "q", "eq_plastic_strain", "plastic_dissipation"]
        diffs = {c: abs(float(ro[c]) - float(rb[c])) if rb[c] and ro[c] else (0.0 if rb[c] == ro[c] else float("nan")) for c in cols}
        psb = [x for x in (rb["plastic_strain_xyz"] or "").split(";")]
        pso = [x for x in (ro["plastic_strain_xyz"] or "").split(";")]
        if psb == pso:
            diffs["plastic_strain_xyz"] = 0.0
        else:
            diffs["plastic_strain_xyz"] = max((abs(float(x) - float(y)) for x, y in zip(pso, psb)), default=float("nan"))
        dmax = max(diffs.values())
        total += 1
        if dmax == 0.0:
            bitwise += 1
        worst["vs_baseline"] = max(worst["vs_baseline"], dmax)
        # references
        err_be = max(abs(float(ro["sx"]) - float(ro["ref_sx"])),
                     abs(float(ro["sy"]) - float(ro["ref_sy"])),
                     abs(float(ro["txy"]) - float(ro["ref_txy"])))
        err_con = None
        if ro["ref_con3d_sx"]:
            err_con = max(abs(float(ro["sx"]) - float(ro["ref_con3d_sx"])),
                          abs(float(ro["sy"]) - float(ro["ref_con3d_sy"])),
                          abs(float(ro["txy"]) - float(ro["ref_con3d_txy"])))
        worst["vs_modal_be"] = max(worst["vs_modal_be"], err_be)
        if err_con is not None:
            worst["vs_con3d"] = max(worst["vs_con3d"], err_con)
        rows.append({"law": key[0], "workload": key[1], "kind": key[2], "index": key[3],
                     "plastic": ro["plastic"],
                     "max_abs_diff_vs_baseline": dmax,
                     "bitwise_equal_vs_baseline": int(dmax == 0.0),
                     "err_vs_modal_be_mpa": err_be,
                     "err_vs_constrained3d_mpa": err_con if err_con is not None else "",
                     "optimized_sx": ro["sx"], "optimized_sy": ro["sy"], "optimized_txy": ro["txy"],
                     "baseline_sx": rb["sx"], "baseline_sy": rb["sy"], "baseline_txy": rb["txy"]})
    write_csv(RES / "numerical_regression.csv", rows,
              ["law", "workload", "kind", "index", "plastic",
               "max_abs_diff_vs_baseline", "bitwise_equal_vs_baseline",
               "err_vs_modal_be_mpa", "err_vs_constrained3d_mpa",
               "optimized_sx", "optimized_sy", "optimized_txy",
               "baseline_sx", "baseline_sy", "baseline_txy"])
    return {"verify_rows": total, "bitwise_equal": bitwise, "worst": worst}


def dump_regression():
    """Bitwise comparison of the Python response dumps (stress + full tangent +
    committed observables) over all workloads."""
    out = []
    for law in ("projected", "j2"):
        b = [l.rstrip("\n") for l in (BASE / f"responses_baseline.csv").read_text().splitlines() if l]
        o = [l.rstrip("\n") for l in (OPT / f"responses_optimized.csv").read_text().splitlines() if l]
        bb = [l for l in b if l.startswith(law + ",")]
        oo = [l for l in o if l.startswith(law + ",")]
        assert len(bb) == len(oo) and len(bb) > 0
        nbit = sum(1 for x, y in zip(bb, oo) if x == y)
        maxd = 0.0
        for x, y in zip(bb, oo):
            if x != y:
                xf, yf = x.split(","), y.split(",")
                for a, c in zip(xf, yf):
                    if a != c:
                        try:
                            maxd = max(maxd, abs(float(a) - float(c)))
                        except ValueError:
                            maxd = float("inf")
        out.append({"law": law, "rows": len(bb), "bitwise_equal_rows": nbit,
                    "max_abs_diff": maxd})
    # initial-state probe
    pb = (BASE / "initial_state_baseline.csv").read_text().splitlines()
    po = (OPT / "initial_state_optimized.csv").read_text().splitlines()
    nbit = sum(1 for x, y in zip(pb, po) if x == y)
    maxd = 0.0
    for x, y in zip(pb, po):
        if x != y:
            for a, c in zip(x.split(","), y.split(",")):
                if a != c:
                    try:
                        maxd = max(maxd, abs(float(a) - float(c)))
                    except ValueError:
                        maxd = float("inf")
    out.append({"law": "projected(initial-state probe)", "rows": len(pb) - 1,
                "bitwise_equal_rows": nbit - 1 if pb[0] == po[0] else nbit,
                "max_abs_diff": maxd})
    with (RES / "numerical_regression.csv").open("a", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow([])
        w.writerow(["dump_comparison", "law", "rows", "bitwise_equal_rows", "max_abs_diff"])
        for r in out:
            w.writerow(["response_dump", r["law"], r["rows"], r["bitwise_equal_rows"], r["max_abs_diff"]])
    return out


# ------------------------------------------------------ contract check summary
def contract_checks(timings):
    checks = []

    def add(name, ok, detail):
        checks.append({"check": name, "status": "PASS" if ok else "FAIL", "detail": detail})

    # probe flags from both timing raws
    for impl, d in (("baseline", BASE), ("optimized", OPT)):
        rows = read_csv(d / "timing_raw.csv")
        trial_probe_bad = [r for r in rows if r["law"] == "projected" and r["op"] in ("stress", "tangent", "combined")
                           and r["history_unchanged"] == "0"]
        untouched_bad = [r for r in rows if r["law"] == "projected" and r["op"] in ("stress", "tangent", "combined")
                         and r["untouched_ok"] == "0"]
        probe_bad = [r for r in rows if r["law"] == "projected" and r["op"] in ("stress", "tangent", "combined")
                     and r["probe_identical"] == "0"]
        add(f"{impl}: projected trial ops leave committed history unchanged (probe+snapshot)",
            not trial_probe_bad, f"{len(trial_probe_bad)} violating rows")
        add(f"{impl}: projected unrequested output buffers untouched",
            not untouched_bad, f"{len(untouched_bad)} violating rows")
        add(f"{impl}: projected probe response bitwise identical after timed batches",
            not probe_bad, f"{len(probe_bad)} violating rows")
        fr = [r for r in rows if r["op"] == "finalize_repeat" and r["law"] == "projected" and r["history_unchanged"] == "1"]
        fr_all = [r for r in rows if r["op"] == "finalize_repeat" and r["law"] == "projected" and r["batch"] == "30"]
        add(f"{impl}: repeated finalize at committed target idempotent",
            len(fr) == len(fr_all) and len(fr) > 0, f"{len(fr)}/{len(fr_all)} probe rows idempotent")
    # test logs
    for impl, d in (("baseline", BASE), ("optimized", OPT)):
        log = (d / f"test_{impl}.log").read_text(errors="replace")
        for suite, key in (("supplied test_projected_combined_response + extended 05b contracts", "task05b_contract_tests_exit=0"),
                           ("native baseline + canonical + reference + canonical inputs", "native_regression_exit=0"),
                           ("03b / 03b.1 / 04 qualification regression", "qualification_regression_exit=0")):
            add(f"{impl}: {suite}", key in log, log[log.find(key):log.find(key) + 40].splitlines()[0] if key in log else "missing")
        add(f"{impl}: initial-state probe and response dumps produced",
            (d / f"initial_state_{impl}.csv").exists() and (d / f"responses_{impl}.csv").exists(), "")
    # clock overhead
    clock = [r for r in timings if r["op"] == "clock" and r["law"] == "projected"]
    if clock:
        add("steady_clock per-call overhead quantified (clock op)", True,
            f"median {statistics.median([r['baseline_median_ns'] for r in clock if r.get('baseline_median_ns')]):.2f} ns/call baseline; "
            f"optimized {statistics.median([r['optimized_median_ns'] for r in clock if r.get('optimized_median_ns')]):.2f} ns/call")
    write_csv(RES / "response_contract_checks.csv", checks, ["check", "status", "detail"])
    return checks


# ------------------------------------------------------------------ metadata
def metadata(timings):
    inst = ROOT / ".build" / "install"
    libs = sorted(p.name for p in (inst / "libs").glob("*.so")) if (inst / "libs").exists() else []
    env = {
        "task": "05b fused projected constitutive response + controlled performance regression",
        "kratos_pin": PIN,
        "kratos_source_revision": run(["git", "-C", "/home/sebastian/task03a-kratos-v10.4.3/Kratos", "rev-parse", "HEAD"]),
        "repo_head_at_start": "27307d5d938d8971da0eeb4a75f956ea06a42497",
        "patch": {
            "file": "/c/Users/sflab/Downloads/kratos-plane-stress-task05b-fused-response.patch",
            "sha256": sha_raw("/mnt/c/Users/sflab/Downloads/kratos-plane-stress-task05b-fused-response.patch"),
            "state": "already applied to the working tree by the owner; verified with git apply --check --reverse; "
                     "tracked-file hunks identical to the patch",
        },
        "compiler": run(["g++-13", "--version"]).splitlines()[0] if run(["g++-13", "--version"]) else "g++-13",
        "build_type": "Release (-O3 -DNDEBUG)",
        "benchmark_compile_flags": "g++-13 -std=c++20 -O3 -DNDEBUG -fPIC -fopenmp -funroll-loops (scripts/build_constitutive_benchmark_05b.sh)",
        "python_version": sys.version.split()[0],
        "platform": platform.platform(),
        "wsl": run(["cat", "/proc/sys/kernel/osrelease"]),
        "cpu_model": (re.search(r"model name\s*:\s*(.+)", Path("/proc/cpuinfo").read_text()) or [None, "unknown"])[1],
        "thread_settings": {"OMP_NUM_THREADS": "1", "affinity": "taskset -c 4 for all benchmark process runs",
                            "LD_PRELOAD": "unset"},
        "schedule": "workloads sorted by name; per rep, law order and op order rotated by rep (deterministic; "
                    "identical --laws/--ops/--reps for baseline and optimized); 3 interleaved process runs "
                    "(optimized run1, baseline run2, optimized run2, baseline run3, optimized run3; baseline run1 first)",
        "reps": 7, "batches": 30, "pool_size": 512, "history_steps": 96,
        "material": {"E_MPa": E, "nu": NU, "fy_MPa": FY, "H_MPa": 0.0},
        "workload_seed": 20261205,
        "baseline_install": str(ROOT / ".build" / "install-task05b-baseline"),
        "optimized_install": str(inst),
        "baseline_core_sha256": sha_raw(ROOT / ".build/install-task05b-baseline/libs/libKratosShellConstitutiveLawsCore.so") if (ROOT / ".build/install-task05b-baseline/libs/libKratosShellConstitutiveLawsCore.so").exists() else "",
        "optimized_core_sha256": sha_raw(inst / "libs/libKratosShellConstitutiveLawsCore.so") if (inst / "libs/libKratosShellConstitutiveLawsCore.so").exists() else "",
        "loaded_application_libraries": libs,
        "workload_hashes": "results/constitutive_optimization/workload_input_hashes.txt",
        "source_and_binary_hashes": "results/constitutive_optimization/baseline/source_and_binary_hashes.txt",
    }
    (RES / "metadata.json").write_text(json.dumps(env, indent=2) + "\n", encoding="utf-8")
    return env


def reproduction():
    cmds = """# Task 05b reproduction (Debian WSL2, pinned Kratos v10.4.3 96bad120e292818e24589cb5edc5a1237c89c550)
# Windows repo: /c/Users/sflab/kratos-plane-stress ; WSL build copy: /home/sebastian/task03a-kratos-v10.4.3/kratos-plane-stress
# 0. sync working tree to the WSL build copy (excluding .git/.build):
rsync -a --delete --exclude=.git --exclude=.build --exclude=__pycache__ --exclude='.venv*' \\
  /mnt/c/Users/sflab/kratos-plane-stress/ /home/sebastian/task03a-kratos-v10.4.3/kratos-plane-stress/
# 1. baseline binaries were preserved BEFORE the rebuild:
cp -a .build/install .build/install-task05b-baseline   # hashes in results/constitutive_optimization/baseline/source_and_binary_hashes.txt
# 2. corrected benchmark, baseline binary (rpath to preserved baseline install):
bash scripts/build_constitutive_benchmark_05b.sh constitutive_benchmark_task05b_baseline .build/install-task05b-baseline
# 3. baseline process runs (interleaved with optimized; taskset -c 4, OMP_NUM_THREADS=1):
bash scripts/run_optimization_bench_05b.sh baseline .build/install-task05b-baseline .build/constitutive_benchmark_task05b_baseline run1
# 4. optimized build (incremental; only ShellConstitutiveLawsApplication objects recompiled):
cmake --build .build/build --target install --parallel 8      # log: results/constitutive_optimization/optimized/build.log
nm -DC .build/install/libs/libKratosShellConstitutiveLawsCore.so | grep 'PlaneStressJ2ProjectedLaw::CalculateMaterialResponsePK2'   # PRESENT
bash scripts/build_constitutive_benchmark_05b.sh constitutive_benchmark_task05b_optimized .build/install
# 5. optimized process runs:
bash scripts/run_optimization_bench_05b.sh optimized .build/install .build/constitutive_benchmark_task05b_optimized run1
#    (runs 2 and 3 for both implementations, interleaved, as listed in metadata.json schedule)
# 6. workloads regenerated with the Task 05 generator/seed and verified byte-identical:
PYTHONPATH=. python3 scripts/generate_constitutive_workloads.py
# 7. contract + regression tests and deterministic dumps for both implementations:
bash scripts/build_task05b_probe.sh task05b_probe_baseline .build/install-task05b-baseline
bash scripts/build_task05b_probe.sh task05b_probe_optimized .build/install
bash scripts/run_task05b_tests.sh baseline .build/install-task05b-baseline .build/task05b_probe_baseline
bash scripts/run_task05b_tests.sh optimized .build/install .build/task05b_probe_optimized
# 8. analysis:
python3 scripts/analyze_constitutive_optimization.py
"""
    (RES / "reproduction_commands.txt").write_text(cmds, encoding="utf-8")


def main():
    timings = summarize_timings()
    ver = verify_regression()
    dumps = dump_regression()
    checks = contract_checks(timings)
    env = metadata(timings)
    reproduction()

    def med(law, op, workload=None, impl="optimized"):
        vals = [r[f"{impl}_median_ns"] for r in timings
                if r["law"] == law and r["op"] == op and (workload is None or r["workload"] == workload)]
        return statistics.median(vals) if vals else float("nan")

    plastic_workloads = ["C_plastic_virgin", "D_plastic_nonvirgin", "E_nonproportional_plastic",
                         "F2_near_yield_plastic", "G_large_overstress"]
    summary = {
        "task": "05b fused projected constitutive response",
        "integration_call_counts (algorithmic, source-verified)": {
            "stress-only": {"baseline": 1, "optimized": 1},
            "tangent-only": {"baseline": 1, "optimized": 1},
            "combined": {"baseline": 2, "optimized": 1},
            "finalize": {"baseline": 1, "optimized": 1},
            "combined+finalize": {"baseline": 3, "optimized": 2},
        },
        "combined_median_ns": {
            f"{impl}_{wl}": round(med("projected", "combined", wl, impl), 3)
            for wl in ["A_elastic_virgin", "C_plastic_virgin", "E_nonproportional_plastic",
                       "F2_near_yield_plastic", "G_large_overstress", "H_mixed_history"]
            for impl in ("baseline", "optimized")
        },
        "combined_speedup_plastic_workloads": round(
            statistics.median([r["baseline_median_ns"] / r["optimized_median_ns"] for r in timings
                               if r["law"] == "projected" and r["op"] == "combined" and r["workload"] in plastic_workloads]), 3),
        "combined_speedup_elastic": round(
            med("projected", "combined", "A_elastic_virgin", "baseline") /
            med("projected", "combined", "A_elastic_virgin", "optimized"), 3),
        "stress_only_speedup_projected": round(med("projected", "stress", None, "baseline") / med("projected", "stress", None, "optimized"), 3),
        "tangent_only_speedup_projected": round(med("projected", "tangent", None, "baseline") / med("projected", "tangent", None, "optimized"), 3),
        "increment_total_speedup_projected": round(med("projected", "increment_total", "H_mixed_history", "baseline") /
                                                   med("projected", "increment_total", "H_mixed_history", "optimized"), 3),
        "optimized_vs_stock_combined_plastic": round(med("stock", "combined", "C_plastic_virgin", "optimized") /
                                                     med("projected", "combined", "C_plastic_virgin", "optimized"), 2),
        "optimized_vs_j2_combined_plastic": round(med("j2", "combined", "C_plastic_virgin", "optimized") /
                                                  med("projected", "combined", "C_plastic_virgin", "optimized"), 2),
        "clock_overhead_ns_per_call": round(med("projected", "clock", None, "baseline"), 3),
        "numerical_regression": ver,
        "response_dumps": dumps,
        "contract_checks": {"total": len(checks), "passed": sum(1 for c in checks if c["status"] == "PASS")},
        "notes": [
            "Historical Task 05 timings (results/constitutive_performance/) used the uncorrected harness and are "
            "kept as the historical baseline; all Task 05b numbers come from the corrected harness measured fresh "
            "on both implementations.",
            "stock law writes both output buffers regardless of request flags (untouched_ok=0 for stock "
            "stress-only/tangent-only rows) — unchanged control behavior, not a harness artifact.",
            "j2/stock SHELL_CL_* GetValue observables are trial-state; only the projected law exposes committed "
            "values, so committed-state evidence for j2/stock is the bitwise probe response.",
        ],
    }
    (RES / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2)[:4000])
    print("wrote deliverables to", RES)


if __name__ == "__main__":
    main()
