"""Run structural comparisons with fresh models and archive each fixed-step outcome."""
import argparse
import csv
import hashlib
import json
import os
import platform
import shlex
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

from definitions import BASE_MESH, BASE_SUBDIVISIONS, CASES, ELEMENTS, LAWS, METRICS, vertices
from generate import CANONICAL, GALLERY, ROOT, create, dump


FILES = {
    "M01F": "membrane_comparison", "M01": "membrane_comparison", "M01S": "membrane_comparison",
    "B01": "bending_comparison", "B02": "combined_membrane_bending",
    "P01": "plate_comparison", "CRB": "corotational_comparison",
}


def command(*args):
    return subprocess.check_output(args, text=True).strip()


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def table(out, filename, rows):
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with (out / f"{filename}.csv").open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def definitions(out):
    dump(out / "benchmark_definitions.json", {
        "units": "N, mm, MPa, radians", "laws": LAWS,
        "elements": {f"{family}_{'corotational' if corot else 'linear'}": law
                     for (family, corot), law in ELEMENTS.items()},
        "cases": {case: dict(length=g[0], width=g[1], thickness=g[2], description=g[3],
                           base_mesh=BASE_MESH[case], subdivisions=BASE_SUBDIVISIONS[case], vertices=vertices(case))
                  for case, g in CASES.items()},
        "free_dofs": {
            "M01F": "ux except left and uy except origin; transverse and rotational DOFs fixed",
            "M01_M01S": "uy except origin; ux fixed on both axial faces, rotations fixed",
            "B01_B02": "ux and w off the root, theta_y except on root and tip",
            "P01": "interior w and rotations except tangent-slope restraints on simply supported edges",
            "CRB": "ux, w and theta_y off the root; orientations advanced by standard static scheme",
        },
        "reference": {"M01F": "homogeneous uniaxial elasticity",
                      "M01": "closed-form uniaxial stress ideal plastic history",
                      "M01S": "homogeneous mixed strain/traction plane-stress modal backward Euler",
                      "B01": "cylindrical plane-stress Simpson-section modal backward Euler",
                      "B02": "cylindrical Simpson-section modal backward Euler with axial equilibrium root solve",
                      "P01": "Kirchhoff single Navier mode; unstabilized Mindlin correction shown separately",
                      "CRB": "independent Simpson-section moment equilibrium and inextensible circular arc"},
        "stock_initial_increment": "first fixed step is elastic; no ProcessInfo overrides",
        "command_order": ["axial_force_N", "edge_extension_mm", "shear_traction_MPa",
                          "edge_rotation_rad", "end_moment_Nmm", "pressure_MPa"],
    })
    dump(out / "acceptance_metrics.json", METRICS)


def provenance(out):
    from kratos_section import env_record
    install = Path(os.environ["KRATOS_INSTALL"])
    source = os.environ["KRATOS_SOURCE"]
    previous = json.loads((ROOT / "results/modern_shell_integration/coverage_closure/metadata.json").read_text())
    baseline = json.loads((ROOT / "results/modern_shell_integration/metadata.json").read_text())
    record = env_record()
    revision = command("git", "-C", source, "rev-parse", "HEAD")
    assert revision == previous["kratos_pin"] == record["kratos_pin"]
    assert record["lib_sha256"] == previous["lib_sha256"]
    maps = {s.split()[-1] for s in Path("/proc/self/maps").read_text().splitlines() if ".so" in s}
    loaded = {k: str((install / "libs" / k).resolve()) for k in record["lib_sha256"]}
    assert set(loaded.values()) <= maps
    symbols = [s for s in command("nm", "-DC", loaded["libKratosShellConstitutiveLawsCore.so"]).splitlines()
               if "Kratos::PlaneStressJ2ProjectedLaw::CalculateMaterialResponsePK2(" in s]
    assert len(symbols) == 1
    build = install.parent / "build"
    cmake = [s for s in (build / "CMakeCache.txt").read_text().splitlines()
             if s.startswith(("CMAKE_CXX_FLAGS:", "CMAKE_CXX_FLAGS_RELEASE:", "CMAKE_BUILD_TYPE:"))]
    assert "CMAKE_BUILD_TYPE:STRING=Release" in cmake
    commands_db = json.loads((build / "compile_commands.json").read_text())
    tracked = ("plane_stress_j2_projected_law.cpp", "plane_stress_j2_elastoplastic_law.cpp",
               "cs_dsg3_thick_shell_element_3D3N.cpp", "mitc_thick_shell_element_3D4N.cpp",
               "thickness_integrated_isotropic_constitutive_law.cpp", "model_part.cpp")
    flags = {Path(item["file"]).name: [arg for arg in shlex.split(item["command"])
             if arg.startswith(("-f", "-m", "-O", "-std=", "-DNDEBUG"))]
             for item in commands_db if Path(item["file"]).name in tracked}
    source_status = command("git", "-C", source, "status", "--short", "--branch")
    cpu = next(s.split(":", 1)[1].strip() for s in Path("/proc/cpuinfo").read_text().splitlines()
               if s.startswith("model name"))
    record.update(kratos_source=source, source_revision=revision, loaded_libraries=loaded,
                  fused_symbol=symbols[0], optimized_library_loaded=True,
                  core_provenance=baseline["stock_vs_patched_core"], source_status=source_status.splitlines(),
                  compiler=command("g++-13", "--version").splitlines()[0], cmake=cmake, target_build_flags=flags,
                  blas_threads={k: os.environ.get(k) for k in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")},
                  cpu=cpu, affinity=sorted(os.sched_getaffinity(0)), architecture=platform.machine(),
                  python_executable=sys.executable, python_no_user_site=os.environ.get("PYTHONNOUSERSITE"),
                  workspace_revision=command("git", "rev-parse", "HEAD"),
                  solver=dict(strategy="standard static full Newton", builder="block",
                              linear_solver="skyline_lu_factorization", max_iterations=35,
                              tangent_rebuild_level=2, fixed_increments=True, line_search=False,
                              relative=1e-8, absolute_per_free_dof=1e-8,
                              compute_reactions=True, move_mesh="corotational cases only"))
    dump(out / "metadata.json", record)
    print("Verified mapped libraries and Release source pin", revision, flush=True)


def specs(group):
    families = ["MITC4", "CSDSG3"]
    if group == "smoke":
        yield from [("smoke", c, f, law, *BASE_MESH[c], BASE_SUBDIVISIONS[c], 5, False, "full")
                    for c, f, law in [("M01F", "MITC4", "E"), ("M01", "MITC4", "P"),
                        ("M01", "CSDSG3", "P"), ("M01S", "MITC4", "P"), ("M01S", "CSDSG3", "P"),
                        ("B01", "MITC4", "C"), ("B02", "CSDSG3", "P"),
                        ("P01", "MITC4", "P"), ("CRB", "MITC4", "P"), ("B01", "CSDSG3", "S")]]
    if group == "linear":
        for case in ("M01F", "M01", "M01S", "B01", "B02", "P01"):
            for family in families:
                for law in ("E", "P", "C", "S"):
                    yield ("primary", case, family, law, *BASE_MESH[case], BASE_SUBDIVISIONS[case], 5, False, "full")
    if group == "refinement":
        for family in families:
            for case, meshes in {
                "M01F": [(2, 1), (8, 4)], "M01": [(1, 1), (1, 4)],
                "B01": [(2, 1), (8, 2)], "B02": [(2, 1), (8, 2)],
                "P01": [(4, 4), (12, 12)],
            }.items():
                for nx, ny in meshes:
                    for law in (("E", "P") if case == "P01" else ("P",)):
                        yield ("mesh", case, family, law, nx, ny, BASE_SUBDIVISIONS[case], 5, False, "full")
            for case in ("B01", "B02"):
                for layers in (3, 9):
                    yield ("thickness", case, family, "P", *BASE_MESH[case], BASE_SUBDIVISIONS[case], layers, False, "full")
        for case in ("M01S", "B01", "B02", "P01"):
            for law in ("P", "C", "S"):
                for subdivisions in ((4, 16, 32, 64) if case != "P01" else (4, 16)):
                    yield ("increments", case, "MITC4", law, *BASE_MESH[case],
                           subdivisions, 5, False, "full" if case != "P01" or law == "P" else "response")
        for law in ("P", "C", "S"):
            for subdivisions in (16, 32, 64):
                yield ("increments", "M01S", "CSDSG3", law, *BASE_MESH["M01S"],
                       subdivisions, 5, False, "full")
        for case in ("B01", "P01"):
            yield ("orientation", case, "CSDSG3", "P", *BASE_MESH[case], BASE_SUBDIVISIONS[case], 5, True, "full")
    if group == "spatial_fine":
        for case in ("B01", "B02"):
            for family in families:
                for nx, ny in ((2, 1), (4, 1), (8, 2)):
                    yield ("mesh_fine_steps", case, family, "P", nx, ny, 64, 5, False, "full")
    if group == "corotational":
        for family in families:
            for law in ("E", "P", "C", "S"):
                for subdivisions in (8, 16):
                    yield ("corotational", "CRB", family, law, *BASE_MESH["CRB"], subdivisions, 5, False, "full")
    if group == "timing":
        # 2 warm-ups and 4 complete measurements per law. Rotate the order.
        for case, mesh, n in (("M01S", (1, 12), 16), ("B02", (8, 3), 32)):
            orders = ("PCS", "SCP", "CSP", "SPC", "PCS", "CPS")
            for repeat, order in enumerate(orders):
                for law in order:
                    yield (f"timing_{repeat}", case, "MITC4", law, *mesh, n, 5, False, "timing")
        for case, mesh, increments in (("M01S", (1, 12), (4, 8, 16, 32)),
                                       ("B02", (8, 3), (16, 32, 48, 64))):
            for subdivisions in increments:
                for repeat, order in enumerate(("PCS", "SCP", "CSP", "SPC")):
                    for law in order:
                        yield (f"cost_{repeat}", case, "MITC4", law, *mesh, subdivisions, 5, False, "cost")
            yield ("cost_reference", case, "MITC4", "P", *mesh, 128, 5, False, "cost")


def run_id(spec):
    label, case, family, law, nx, ny, subdivisions, layers, _, _ = spec
    return f"{label}_{case}_{family}_{law}_{nx}x{ny}_n{subdivisions}_z{layers}"


def run_one(directory, out, spec):
    from observe import Observation
    import task06a1_trace
    import task06b_newton

    label, case, family, law, nx, ny, subdivisions, layers, alternate, mode = spec
    name = run_id(spec)
    base = dict(run=name, series=label, case=case, family=family, law=law, nx=nx, ny=ny,
                subdivisions=subdivisions, layers=layers, alternate=alternate)
    create(directory, case, family, law, nx, ny, subdivisions, layers, alternate)
    analysis = Observation(directory, task06b_newton, task06a1_trace.snapshot, mode)
    failure = None
    try:
        analysis.Run()
    except RuntimeError as err:
        if analysis.negative_step is None:
            raise
        failure = str(err)
    data = {FILES[case]: analysis.response, "equilibrium_checks": analysis.equilibrium,
            "global_newton_history": analysis.newton, "material_history_checks": analysis.history,
            "energy_diagnostics": analysis.energy}
    timing = dict(status="rejected" if failure else "accepted",
                  accepted_steps=len(analysis.response) if mode != "timing" else
                  (analysis.negative_step - 1 if failure else len(analysis.benchmark["path"])),
                  rejected_at=analysis.negative_step, failure=failure, **analysis.timing_record())
    if failure and hasattr(analysis, "solver_error"):
        timing["failure"] += " | " + analysis.solver_error.splitlines()[1]
    timing["cpu_affinity"] = " ".join(map(str, sorted(os.sched_getaffinity(0))))
    if mode in ("timing", "cost"):
        data["structural_timing_raw"] = [timing]
    record = base | timing
    if analysis.response:
        record.update(analysis.response[-1])
        record["total_iterations"] = sum(row["iterations"] for row in analysis.response)
    data["runs"] = [record]
    for key, rows in data.items():
        data[key] = [base | row for row in rows]
    dump(out / f"{name}.json", data)
    print(f"{name} status={timing['status']} steps={timing['accepted_steps']} "
          f"linear_calls={timing['linear_solver_calls']} {failure or ''}", flush=True)


def canonical(out):
    logroot = out / "examples"
    logroot.mkdir(exist_ok=True)
    for case, family in CANONICAL:
        directory = GALLERY / f"{case.lower()}_{family.lower()}"
        required = ("MainKratos.py", "BenchmarkSetup.py", "Benchmark.json",
                    "ProjectParameters.json", "StructuralMaterials.json", "Mesh.mdpa")
        if not all((directory / f).is_file() for f in required):
            raise FileNotFoundError(directory)
        argv = [sys.executable, "-u", "MainKratos.py"]
        logpath = logroot / f"{directory.name}.log"
        with logpath.open("w", encoding="utf-8") as log:
            log.write(f"cwd={directory}\nargv={' '.join(argv)}\n")
            log.flush()
            rc = subprocess.run(argv, cwd=directory, stdout=log, stderr=subprocess.STDOUT).returncode
            log.write(f"exit={rc}\n")
        print(f"{directory.name} exit={rc}", flush=True)
        if rc:
            raise RuntimeError(f"Canonical example failed. See {logpath}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("group", choices=("definitions", "provenance", "smoke", "linear",
                                         "refinement", "spatial_fine", "corotational", "timing", "canonical"))
    parser.add_argument("out", type=Path)
    parser.add_argument("--observer", type=Path)
    parser.add_argument("--work-json", type=Path)
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    if args.group in ("definitions", "provenance", "canonical"):
        globals()[args.group](out)
        return
    if args.observer is None or args.work_json is None:
        parser.error("--observer and --work-json are required for campaigns")
    sys.path.insert(0, str(args.observer.resolve()))
    work = args.work_json.resolve()
    work.mkdir(parents=True, exist_ok=True)
    import KratosMultiphysics as KM
    KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
    dump(out / f"{args.group}_run_plan.json", list(specs(args.group)))
    with tempfile.TemporaryDirectory(prefix="kratos06b-") as directory:
        deck = Path(directory)
        for spec in specs(args.group):
            run_one(deck, work, spec)


if __name__ == "__main__":
    main()
