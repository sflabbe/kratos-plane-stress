"""Launch the C01b gallery and native probes."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

from scripts.taskc01b.campaign import GALLERY, GALLERY_MODERN, PYTHON, ROOT, json_file

PIN = "96bad120e292818e24589cb5edc5a1237c89c550"
CORE = {
    "S": "d59b91b38157407f2e69f7a5b7cdbe0dbaa4938b3f94eda28b1d60fa2c1327cb",
    "G": "fda39024b9492ced6121ff29d0351f105380c4bb6e184741e700a1b82a2e43f5",
}
AB2 = "c8ce78230266df55e64dd92d182a29f79d824e169f5140207fca8ac148f2a85f"


def command(*args):
    return subprocess.check_output(args, text=True, errors="replace").strip()


def provenance():
    import KratosMultiphysics
    import KratosMultiphysics.ContactStructuralMechanicsApplication
    import KratosMultiphysics.ShellConstitutiveLawsApplication
    import KratosMultiphysics.ShellContactApplication
    import KratosMultiphysics.StructuralMechanicsApplication

    mode = os.environ["CONTACT_ENV"]
    source = Path(os.environ["KRATOS_SOURCE"])
    install = Path(os.environ["KRATOS_INSTALL"])
    paths = {Path(line.split()[-1]) for line in Path("/proc/self/maps").read_text().splitlines()
             if ".so" in line and ("/Kratos" in line or "libKratos" in line or "AB2.so" in line)}
    mapped = {p.name: dict(path=str(p), sha256=hashlib.sha256(p.read_bytes()).hexdigest())
              for p in sorted(paths)}
    revision = command("git", "-C", source, "rev-parse", "HEAD")
    core = mapped["libKratosCore.so"]
    if revision != PIN or core["sha256"] != CORE[mode]:
        raise RuntimeError(f"Unexpected Kratos source or loaded Core: {revision}, {core}")
    if mode == "G" and mapped["AB2.so"]["sha256"] != AB2:
        raise RuntimeError("The mapped preloader does not match the previously qualified G01d A+B2 binary")
    config = install.parent / "build/CMakeCache.txt"
    ld = {k: os.environ.get(k, "") for k in ("LD_LIBRARY_PATH", "LD_PRELOAD", "PYTHONPATH")}
    applications = sorted(p for p in paths if "KratosShell" in p.name)
    fused = [s for s in command("nm", "-DC", mapped["libKratosShellConstitutiveLawsCore.so"]["path"]).splitlines()
             if "PlaneStressJ2ProjectedLaw::CalculateMaterialResponsePK2(" in s]
    if not fused:
        raise RuntimeError("Expected fused projected PK2 symbol missing")
    candidate_source = Path(os.environ["C01B_G01D_TEST"]).parents[2]
    result = dict(environment=mode, source_revision=revision, source_path=str(source),
                  source_status=command("git", "--no-optional-locks", "-C", source, "status", "--short", "--branch"),
                  interposition_source_revision=command("git", "-C", candidate_source, "rev-parse", "HEAD")
                  if mode == "G" else None,
                  interposition_source_status=command("git", "--no-optional-locks", "-C", candidate_source,
                                                      "status", "--short", "--branch") if mode == "G" else None,
                  python=sys.version, compiler=command("g++-13", "--version").splitlines()[0],
                  build=[line for line in config.read_text().splitlines()
                         if line.startswith(("CMAKE_BUILD_TYPE:", "CMAKE_CXX_COMPILER:", "CMAKE_CXX_FLAGS_RELEASE:"))],
                  threading={k: os.environ[k] for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")},
                  dynamic_environment=ld, mapped=mapped, ldd={p.name: command("ldd", p) for p in applications},
                  fused_projected_symbol=fused, kernel=command("uname", "-sr"))
    print("PROVENANCE " + json.dumps(result), flush=True)


def run_modern(campaign):
    observer = Path(os.environ.get("C01B_OBSERVER_PATH", campaign.work / "observer")).resolve()
    os.environ["PYTHONPATH"] += os.pathsep + os.pathsep.join(map(str, (observer, ROOT / "scripts/task06b")))
    records = campaign.run("provenance", [*PYTHON, "-m", "scripts.taskc01b.modern"], prefix="PROVENANCE ")
    if len(records) != 1:
        raise RuntimeError(f"{campaign.env} provenance failed; see archived log")
    json_file(campaign.work / f"{campaign.env}_provenance.json", records[0])
    definitions = campaign.out / "benchmark_definitions.json"
    primary = json.loads(definitions.read_text(encoding="utf-8"))
    if campaign.env == "S":
        primary = [row for row in primary if row["name"] in ("n01_full_tri", "n01_full_quad", "n02_opposed_tri")]
    for data in primary:
        name = data["name"]
        target = campaign.stage(GALLERY_MODERN / name, name)
        campaign.run(name + "_launch", [*PYTHON, "MainKratos.py"], target)
        campaign.run(name + "_observe", [*PYTHON, "-m", "scripts.taskc01b.observe",
                     definitions, name, campaign.work / f"{campaign.env}_{name}.json"], target)
    if campaign.env == "G":
        campaign.run("native_interfaces", [*PYTHON, "-m", "scripts.taskc01b.probes",
                     campaign.work / "native.json"], campaign.work / "G/n01_full_quad")
        campaign.run("rejected_lifecycle", [*PYTHON, "-m", "scripts.taskc01b.lifecycle",
                     campaign.work / "rejected_lifecycle.json"], campaign.work / "G/e02_flexible")
    else:
        for case in ("a_physical_gap", "b_physical_friction", "b_midsurface_control"):
            target = campaign.stage(GALLERY / "stock_shell_contact" / case / "source", "stock_" + case)
            campaign.run("stock_" + case, [*PYTHON, "-m", "scripts.taskc01b.stock",
                         campaign.work / f"S_stock_{case}.json"], target)
        for name in ("b02_csdsg3", "b02_mitc4", "p01_csdsg3", "p01_mitc4"):
            source = ROOT / "examples/structural_mechanics/modern_shell_benchmarks" / name
            target = campaign.stage(source, "control_" + name)
            campaign.run("control_" + name, [*PYTHON, "MainKratos.py"], target)


if __name__ == "__main__":
    provenance()
