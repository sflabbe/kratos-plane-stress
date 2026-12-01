#!/usr/bin/env python3
"""Task 05 — record the native benchmark environment (Sec 4) into
results/constitutive_performance/metadata.json (merged by the analyzer) and
prints it. Run inside Debian WSL2 with the pinned install on PYTHONPATH:
  wsl bash -c 'cd <repo> && source scripts/wsl_env.sh && python3 scripts/record_benchmark_environment.py'
"""
import json
import os
import platform
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results" / "constitutive_performance"
RES.mkdir(parents=True, exist_ok=True)
KRATOS_SRC = Path("/home/sebastian/task03a-kratos-v10.4.3/Kratos")
BUILD = ROOT / ".build" / "build"
INST = ROOT / ".build" / "install"
PIN = "96bad120e292818e24589cb5edc5a1237c89c550"


def run(cmd):
    try:
        return subprocess.run(cmd, capture_output=True, text=True, timeout=60).stdout.strip()
    except Exception as e:  # noqa: BLE001
        return f"unavailable: {e}"


def main():
    import KratosMultiphysics as KM

    rev = run(["git", "-C", str(KRATOS_SRC), "rev-parse", "HEAD"])
    dirty = run(["git", "-C", str(KRATOS_SRC), "status", "--porcelain"])
    cache = {}
    cache_path = BUILD / "CMakeCache.txt"
    if cache_path.exists():
        for line in cache_path.read_text(errors="replace").splitlines():
            m = re.match(r"(CMAKE_BUILD_TYPE|CMAKE_CXX_COMPILER:|CMAKE_CXX_FLAGS[^:]*|KRATOS_SOURCE|KRATOS_SHARED_MEMORY_PARALLELIZATION|USE_MPI):(.*)", line)
            if m:
                cache[m.group(1)] = m.group(2)

    libs = sorted(p.name for p in (INST / "libs").glob("*.so"))
    modules = {}
    for app in ("ConstitutiveLawsApplication", "StructuralMechanicsApplication",
                "ShellConstitutiveLawsApplication"):
        mod = __import__(f"KratosMultiphysics.{app}", fromlist=[app])
        modules[app] = str(Path(mod.__file__).resolve())

    cpuinfo = Path("/proc/cpuinfo").read_text()
    model = re.search(r"model name\s*:\s*(.+)", cpuinfo)
    freq = re.search(r"cpu MHz\s*:\s*([0-9.]+)", cpuinfo)
    mem = Path("/proc/meminfo").read_text()
    mem_total = re.search(r"MemTotal:\s*(\d+)", mem)

    env = {
        "kratos_version_string": KM.Kernel.Version(),
        "kratos_pin": PIN,
        "kratos_source_revision": rev,
        "kratos_source_pinned": rev == PIN,
        "kratos_source_working_tree": dirty if dirty else "clean",
        "kratos_source_note": "Working tree carries the G01d mortar-segmentation modifications; the pinned "
                             "install under .build/install was compiled from the stock Core for constitutive "
                             "purposes (mortar work used library interposition at test time only). The "
                             "constitutive benchmark links the installed libraries directly with no "
                             "interposition (LD_PRELOAD unset), so all three laws run on the same stock Core.",
        "install_prefix": str(INST),
        "loaded_application_libraries": libs,
        "python_modules": modules,
        "cmake_cache": cache,
        "compiler": run(["g++-13", "--version"]).splitlines()[0] if run(["g++-13", "--version"]) else "g++-13",
        "build_compiler": cache.get("CMAKE_CXX_COMPILER:", "unknown"),
        "build_type": cache.get("CMAKE_BUILD_TYPE", "unknown"),
        "release_flags": cache.get("CMAKE_CXX_FLAGS_RELEASE", "unknown"),
        "benchmark_compile_flags": "g++-13 -std=c++20 -O3 -DNDEBUG -fPIC -fopenmp -funroll-loops "
                                   "(same as pinned Release build flags; scripts/build_constitutive_benchmark.sh)",
        "python_version": sys.version,
        "platform": platform.platform(),
        "wsl": run(["cat", "/proc/sys/kernel/osrelease"]),
        "cpu_model": model.group(1) if model else "unknown",
        "cpu_mhz_current": freq.group(1) if freq else "unknown",
        "cpu_count": os.cpu_count(),
        "thread_settings": {"OMP_NUM_THREADS": os.environ.get("OMP_NUM_THREADS", "unset"),
                            "affinity": "taskset -c 4 (single core) for benchmark runs"},
        "memory_total_kb": mem_total.group(1) if mem_total else "unknown",
        "governor": run(["cat", "/sys/devices/system/cpu/cpu4/cpufreq/scaling_governor"]),
        "preload": os.environ.get("LD_PRELOAD", "unset"),
    }
    out = RES / "environment.json"
    out.write_text(json.dumps(env, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(env, indent=2))


if __name__ == "__main__":
    main()
