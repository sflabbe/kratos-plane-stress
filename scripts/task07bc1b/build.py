"""Build the experimental overlay using only the affected Release translation units."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import shlex
import subprocess
from tempfile import TemporaryDirectory

PIN = "96bad120e292818e24589cb5edc5a1237c89c550"
APP = Path("applications/StructuralMechanicsApplication")
SHELL = APP / "custom_elements/shell_elements"
MITC = SHELL / "mitc_thick_shell_element_3D4N.cpp"
REGISTRY = APP / "structural_mechanics_application.cpp"
PYTHON = APP / "custom_python/structural_mechanics_python_application.cpp"
FILES = (MITC, MITC.with_suffix(".hpp"), REGISTRY)


def run(argv, cwd):
    print(f"$ (cd {shlex.quote(str(cwd))} && {shlex.join(argv)})", flush=True)
    subprocess.run(argv, cwd=cwd, check=True)


def git(source, *argv):
    return ["git", "--no-optional-locks", "-C", str(source), *argv]


def build(candidate, output, patch, link_only=False, reuse_objects=None):
    source = Path(os.environ["KRATOS_SOURCE"])
    build_dir = Path(os.environ["KRATOS_BUILD"])
    install = Path(os.environ["KRATOS_INSTALL"])
    if subprocess.check_output(git(source, "rev-parse", "HEAD"), text=True).strip() != PIN:
        raise RuntimeError("The Release checkout must be at the pinned revision")
    output.mkdir(parents=True, exist_ok=True)
    for path in FILES:
        pinned = subprocess.check_output(git(source, "show", f"{PIN}:{path}"))
        if pinned != (source / path).read_bytes():
            raise RuntimeError(f"Existing upstream edit at {path}")
        dest = candidate / path
        if patch:
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(pinned)
    if patch:
        run(git(candidate, "apply", "--check", str(patch)), candidate)
        run(git(candidate, "apply", str(patch)), candidate)
    # A quoted include in the application header must resolve to the overlay's
    # element declaration in both the registry and the Python translation unit.
    app_header = APP / "structural_mechanics_application.h"
    (candidate / app_header).write_bytes((source / app_header).read_bytes())

    database = {e["file"]: e for e in json.loads((build_dir / "compile_commands.json").read_text())}
    replacements = {}
    compile_jobs = []
    for path in (MITC, REGISTRY, PYTHON):
        entry = database[str(source / path)]
        argv = shlex.split(entry["command"])
        obj = Path(entry["output"])
        dest = output / obj.name
        replacements[str(obj)] = str(dest)
        if reuse_objects and path != MITC:
            replacements[str(obj)] = str(reuse_objects / obj.name)
            continue
        argv[argv.index("-o") + 1] = str(dest)
        argv.insert(1, f"-I{candidate / APP}")
        argv.insert(2, f"-I{source / SHELL}")
        if path == MITC:
            argv[3:3] = ["-isystem", os.environ.get("TASK07BC1B_EIGEN", "/usr/include/eigen3")]
        if path != PYTHON:
            argv[argv.index("-c") + 1] = str(candidate / path)
        compile_jobs.append((argv, Path(entry["directory"])))
    if not link_only:
        with ThreadPoolExecutor(max_workers=2) as pool:
            for future in [pool.submit(run, argv, cwd) for argv, cwd in compile_jobs]:
                future.result()

    libs = []
    for target in ("KratosStructuralMechanicsCore", "KratosStructuralMechanicsApplication"):
        commands = subprocess.check_output(
            ["ninja", "-C", str(build_dir), "-t", "commands", target], text=True)
        link = commands.splitlines()[-1].split(" && ")
        argv = shlex.split(next(command for command in link if " -shared " in command))
        old_path = Path(argv[argv.index("-o") + 1])
        installed = install / "libs" / old_path.name
        # CMake rewrites the dynamic search path on installation. Verify the
        # executable section rather than comparing the two ELF containers.
        with TemporaryDirectory() as work:
            text = []
            for i, library in enumerate((build_dir / old_path, installed)):
                section = Path(work) / f"text_{i}"
                subprocess.run(["objcopy", "--dump-section", f".text={section}",
                                str(library), str(Path(work) / f"copy_{i}")], check=True)
                text.append(hashlib.sha256(section.read_bytes()).hexdigest())
            print(f"{target} build/installed .text SHA-256: {text}", flush=True)
            if text[0] != text[1]:
                raise RuntimeError(f"Retained recipe code differs from the baseline {installed}")
        new_path = output / old_path.name
        replacements[str(old_path)] = str(new_path)
        argv = [replacements.get(arg, arg) for arg in argv]
        argv = [f"-Wl,--dependency-file={output / (target + '.link.d')}"
                if arg.startswith("-Wl,--dependency-file=") else arg for arg in argv]
        run(argv, build_dir)
        for library in (installed, new_path):
            with library.open("rb") as stream:
                libs.append(dict(path=str(library), sha256=hashlib.file_digest(stream, "sha256").hexdigest()))
    (output / "link_fingerprints.json").write_text(json.dumps(libs, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--patch", type=Path)
    parser.add_argument("--link-only", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("--reuse-objects", type=Path, help=argparse.SUPPRESS)
    args = parser.parse_args()
    build(args.candidate.resolve(), args.output.resolve(), args.patch.resolve() if args.patch else None,
          args.link_only, args.reuse_objects.resolve() if args.reuse_objects else None)


if __name__ == "__main__":
    main()
