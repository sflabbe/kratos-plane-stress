"""Bounded Task 07b-B regression campaign.

Reuses the established Task 07a regression drivers (``stock``, ``structural`` and
``contact`` groups) unchanged, so the previously qualified native material, shell
section and contact controls run against the incrementally staged application.
On top of that it records the library fingerprints and verifies that every
protected production source is byte-identical to the pinned committed revision.

Historical performance campaigns are deliberately not repeated.
"""

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time

REVISION = "96bad120e292818e24589cb5edc5a1237c89c550"
STOCK_CORE = "fda39024b9492ced6121ff29d0351f105380c4bb6e184741e700a1b82a2e43f5"
PROTECTED = (
    "custom_constitutive/plane_stress_j2_projected_5d_law.cpp",
    "custom_constitutive/plane_stress_j2_projected_5d_law.h",
    "custom_constitutive/plane_stress_j2_projected_law.cpp",
    "custom_constitutive/plane_stress_j2_projected_law.h",
    "custom_constitutive/plane_stress_j2_elastoplastic_law.cpp",
    "custom_constitutive/plane_stress_j2_elastoplastic_law.h",
)
UPSTREAM = (
    "kratos/structural_mechanics_application/custom_elements/mitc4_shell_element.cpp",
    "kratos/structural_mechanics_application/custom_elements/mitc4_shell_element.h",
    "kratos/structural_mechanics_application/custom_constitutive/"
    "thickness_integrated_isotropic_constitutive_law.cpp",
)
GROUPS = {
    "stock": "previously qualified native material, section and response-contract suites",
    "structural": "Task 06b B02 combined membrane-bending and P01 plate structural controls",
    "contact": "Task C01b full-quad/E03 and Task C02 C_material_projected contact controls",
}


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def json_file(path, data):
    Path(path).write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def libraries():
    stage = Path(os.environ["TASK07BB_STAGE"])
    install = Path(os.environ["KRATOS_INSTALL"])
    return {str(path): digest(path) for path in (
        stage / "libKratosShellConstitutiveLawsCore.so",
        stage / "KratosShellConstitutiveLawsApplication.cpython-313-x86_64-linux-gnu.so",
        install / "libs/libKratosCore.so",
        install / "libs/libKratosStructuralMechanicsCore.so",
        install / "libs/libKratosConstitutiveLawsCore.so",
    )}


def source_state(repository):
    state = {}
    for relative in PROTECTED:
        name = "applications/ShellConstitutiveLawsApplication/" + relative
        committed = subprocess.check_output(["git", "-C", str(repository), "show", f"HEAD:{name}"],
                                            text=True)
        current = (repository / name).read_text(encoding="utf-8")
        state[name] = dict(identical=committed == current,
                           sha256=hashlib.sha256(current.encode("utf-8")).hexdigest())
    return state


def upstream_state(source):
    """Verify the pinned upstream element and wrapper sources are untouched."""
    state = dict(revision=subprocess.check_output(
        ["git", "-C", str(source), "rev-parse", "HEAD"], text=True).strip())
    status = subprocess.run(["git", "-C", str(source), "status", "--porcelain"], capture_output=True,
                            text=True, check=True).stdout.splitlines()
    state["dirty_paths"] = [line[3:] for line in status]
    for name in UPSTREAM:
        path = source / name
        state[path.name] = digest(path) if path.is_file() else "absent"
    return state


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--groups", default="stock,structural,contact")
    parser.add_argument("--time-cap", type=float, default=5400.0)
    args = parser.parse_args()
    repository = Path(__file__).resolve().parents[2]
    out = (args.out if args.out.is_absolute() else repository / args.out).resolve()
    logs = out / "logs" / "regression"
    logs.mkdir(parents=True, exist_ok=True)
    work = repository / ".build/task07bb/regression"
    before = libraries()
    sources = source_state(repository)
    if not all(item["identical"] for item in sources.values()):
        raise SystemExit("a protected production source differs from the committed revision")
    rows = []
    names = [name.strip() for name in args.groups.split(",") if name.strip()]
    for name in ("native_install", *names):
        target = logs / name
        target.mkdir(parents=True, exist_ok=True)
        argv = (["python3", "-u", "scripts/task07bb/install_check.py"] if name == "native_install" else
                ["python3", "-u", "-m", "scripts.task07a.regression", name, str(target), str(work / name)])
        env = os.environ.copy()
        if name == "structural":
            env["PYTHONPATH"] = os.pathsep.join(
                (env["PYTHONPATH"], str(repository / ".build/task06b/observer"),
                 str(repository / "scripts/task06b")))
        started = time.time()
        log_path = logs / f"{name}.log"
        with log_path.open("w", encoding="utf-8") as log:
            log.write("$ " + " ".join(argv) + "\n")
            log.flush()
            try:
                code = subprocess.run(argv, cwd=repository, timeout=args.time_cap, text=True, env=env,
                                      stdout=log, stderr=subprocess.STDOUT).returncode
                note = GROUPS.get(name, "registered native law loads and resolves")
            except subprocess.TimeoutExpired:
                code, note = -1, f"timeout after {args.time_cap:.0f} s"
        rows.append(dict(group=name, command=" ".join(argv), exit=code,
                         status="PASS" if code == 0 else "FAIL", note=note,
                         seconds=round(time.time() - started, 1),
                         log=str(log_path.relative_to(out)),
                         evidence=str(target.relative_to(out)) if target.exists() else ""))
        print(f"{name}: exit {code}", flush=True)
    after = libraries()
    checks = out / "regression_checks.csv"
    previous = {}
    if checks.is_file():
        with checks.open(newline="", encoding="utf-8") as stream:
            previous = {row["group"]: row for row in csv.DictReader(stream)}
    previous.update({row["group"]: row for row in rows})
    merged = sorted(previous.values(), key=lambda row: ("native_install", "stock", "structural",
                                                        "contact").index(row["group"])
                    if row["group"] in ("native_install", "stock", "structural", "contact") else 9)
    with checks.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(merged)
    metadata_path = out / "regression_metadata.json"
    metadata = json.loads(metadata_path.read_text(encoding="utf-8")) if metadata_path.is_file() else {}
    metadata.update(
        status="PASS" if all(row["status"] == "PASS" for row in merged) else "FAIL",
        kratos_revision=REVISION, stock_core_sha256=STOCK_CORE,
        driver="scripts/task07a/regression.py (unchanged established driver)",
        groups={row["group"]: row["status"] for row in merged},
        libraries_before=metadata.get("libraries_before", before), libraries_after=after,
        libraries_unchanged=metadata.get("libraries_before", before) == after,
        protected_sources=sources, upstream=upstream_state(Path(os.environ["KRATOS_SOURCE"])),
        not_repeated=["historical performance campaigns", "Task 05b optimization campaign",
                      "full Task 07b-A structural campaign"],
        python_version=sys.version.split()[0],
        compiler=os.environ.get("TASK07BB_COMPILER", "g++ 13.3.0"))
    json_file(metadata_path, metadata)
    print(json.dumps({row["group"]: row["status"] for row in merged}, indent=0))


if __name__ == "__main__":
    main()
