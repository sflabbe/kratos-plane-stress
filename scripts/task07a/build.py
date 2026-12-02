"""Incrementally stage the application using its pinned Release build recipes."""

import argparse
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor

REVISION = "96bad120e292818e24589cb5edc5a1237c89c550"
STOCK_CORE = "fda39024b9492ced6121ff29d0351f105380c4bb6e184741e700a1b82a2e43f5"
REPO = Path(__file__).resolve().parents[2]
APP = "ShellConstitutiveLawsApplication"


def run(argv, cwd):
    print(shlex.join(map(str, argv)), flush=True)
    subprocess.run(argv, cwd=cwd, check=True)


def compile_one(entry, source, output, old_app, current_app):
    command = shlex.split(entry["command"])
    command = [arg.replace(str(old_app), str(current_app)) for arg in command]
    command[command.index("-o") + 1] = str(output)
    command[command.index("-c") + 1] = str(source)
    run(command, entry["directory"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kratos", type=Path)
    parser.add_argument("build", type=Path)
    parser.add_argument("install", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    kratos, build, install, output = (
        path.resolve() for path in (args.kratos, args.build, args.install, args.output)
    )
    revision = subprocess.check_output(["git", "-C", kratos, "rev-parse", "HEAD"], text=True).strip()
    core = subprocess.check_output(["sha256sum", install / "libs/libKratosCore.so"], text=True).split()[0]
    if revision != REVISION or core != STOCK_CORE or os.environ.get("LD_PRELOAD"):
        raise RuntimeError(f"Expected pinned source, stock Core and no interposition: {revision}, {core}")
    output.mkdir(parents=True, exist_ok=True)
    current_app = REPO / "applications" / APP
    object_dir = build / "applications" / APP / "CMakeFiles"
    entries = json.loads((build / "compile_commands.json").read_text())
    entries = {
        Path(entry["file"]).name: entry for entry in entries
        if f"/applications/{APP}/" in entry["file"]
    }
    registration = "shell_constitutive_laws_application.cpp"
    binding = "shell_constitutive_laws_python_application.cpp"
    projected = "plane_stress_j2_projected_law.cpp"
    new_law = "plane_stress_j2_projected_5d_law.cpp"
    old_app = Path(entries[registration]["file"]).parent
    for path in current_app.rglob("*.cpp"):
        if path.name in (registration, binding, new_law):
            continue
        old = old_app / path.relative_to(current_app)
        if path.read_text() != old.read_text():
            raise RuntimeError(f"Existing object source differs: {path}")
    if new_law not in (current_app / "CMakeLists.txt").read_text():
        raise RuntimeError("The application CMake target must include the new law")
    jobs = (
        (registration, registration, ""),
        (new_law, projected, "custom_constitutive"),
        (binding, binding, "custom_python"),
    )
    with ThreadPoolExecutor(max_workers=2) as pool:
        futures = [
            pool.submit(compile_one, entries[recipe], current_app / directory / source,
                        output / f"{source}.o", old_app, current_app)
            for source, recipe, directory in jobs
        ]
        for future in futures:
            future.result()

    commands = subprocess.check_output(
        ["ninja", "-t", "commands", f"Kratos{APP}"], cwd=build, text=True
    ).splitlines()
    for target in ("KratosShellConstitutiveLawsCore", f"Kratos{APP}"):
        link = next(line for line in commands if line.startswith(": &&") and
                    f"/{target}.dir/link.d" in line)
        command = shlex.split(link.split(" && ")[1])
        target_path = output / Path(command[command.index("-o") + 1]).name
        command[command.index("-o") + 1] = str(target_path)
        command = [arg for arg in command if not arg.startswith("-Wl,--dependency-file=")]
        for i, arg in enumerate(command):
            name = Path(arg).name
            if name in (registration + ".o", binding + ".o"):
                command[i] = str(output / name)
            elif arg.endswith(".so") and arg.startswith(("applications/", "kratos/")):
                library_dir = output if name == "libKratosShellConstitutiveLawsCore.so" else install / "libs"
                command[i] = str(library_dir / name)
            elif arg.startswith("-Wl,-rpath,"):
                command[i] = f"-Wl,-rpath,{output}:{install / 'libs'}"
        if target.endswith("Core"):
            command.append(str(output / f"{new_law}.o"))
        run(command, build)
        run(["sha256sum", target_path], output)
    run(["ldd", output / "libKratosShellConstitutiveLawsCore.so"], output)
    print(f"Compiled with pinned Release build {build}. Existing objects from {object_dir}.")


if __name__ == "__main__":
    main()
