"""Incrementally stage the ShellConstitutiveLawsApplication for Task 07b-B.

The pinned Release build tree already contains the application objects. Only the
sources intentionally changed by this task are recompiled with the recorded
compile commands, and the two application targets are relinked against the
unchanged pinned libraries. No full Kratos rebuild is performed.
"""

import argparse
import json
import os
from pathlib import Path
import shlex
import subprocess
from concurrent.futures import ThreadPoolExecutor

REVISION = "96bad120e292818e24589cb5edc5a1237c89c550"
STOCK_CORE = "fda39024b9492ced6121ff29d0351f105380c4bb6e184741e700a1b82a2e43f5"
REPO = Path(__file__).resolve().parents[2]
APP = "ShellConstitutiveLawsApplication"
NEW_LAW = "thickness_integrated_plane_stress_j2_projected_5d_section_law.cpp"
REGISTRATION = "shell_constitutive_laws_application.cpp"
VARIABLES = "shell_constitutive_laws_application_variables.cpp"
BINDING = "shell_constitutive_laws_python_application.cpp"
CHANGED = (REGISTRATION, VARIABLES, BINDING, NEW_LAW)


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
    entries = json.loads((build / "compile_commands.json").read_text())
    entries = {
        Path(entry["file"]).name: entry for entry in entries
        if f"/applications/{APP}/" in entry["file"]
    }
    old_app = Path(entries[REGISTRATION]["file"]).parent
    # The pinned build tree predates the staging laws, so only sources that were
    # present when the objects were compiled are compared byte for byte. Every
    # source that is present must be unchanged.
    compared = 0
    for path in current_app.rglob("*.cpp"):
        if path.name in CHANGED:
            continue
        old = old_app / path.relative_to(current_app)
        if not old.exists():
            continue
        if path.read_text() != old.read_text():
            raise RuntimeError(f"Existing object source differs: {path}")
        compared += 1
    if compared == 0:
        raise RuntimeError("The pinned build tree shares no application source with the working tree")
    if NEW_LAW not in (current_app / "CMakeLists.txt").read_text():
        raise RuntimeError("The application CMake target must include the new section law")
    jobs = (
        (REGISTRATION, REGISTRATION, ""),
        (VARIABLES, VARIABLES, ""),
        (NEW_LAW, "plane_stress_j2_projected_law.cpp", "custom_constitutive"),
        (BINDING, BINDING, "custom_python"),
        ("plane_stress_j2_projected_5d_law.cpp", "plane_stress_j2_projected_law.cpp",
         "custom_constitutive"),
    )
    with ThreadPoolExecutor(max_workers=4) as pool:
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
            if name in tuple(f"{source}.o" for source in CHANGED):
                command[i] = str(output / name)
            elif arg.endswith(".so") and arg.startswith(("applications/", "kratos/")):
                library_dir = output if name == "libKratosShellConstitutiveLawsCore.so" else install / "libs"
                command[i] = str(library_dir / name)
            elif arg.startswith("-Wl,-rpath,"):
                command[i] = f"-Wl,-rpath,{output}:{install / 'libs'}"
        if target.endswith("Core"):
            # The staging laws are not part of the pinned build tree, so their
            # objects are appended explicitly.
            for extra in (f"{NEW_LAW}.o", "plane_stress_j2_projected_5d_law.cpp.o"):
                command.append(str(output / extra))
        run(command, build)
        run(["sha256sum", target_path], output)
    run(["ldd", output / "libKratosShellConstitutiveLawsCore.so"], output)
    run(["ldd", output / f"Kratos{APP}.cpython-313-x86_64-linux-gnu.so"], output)
    print(f"Compiled with pinned Release build {build}. Existing objects from "
          f"{build / 'applications' / APP / 'CMakeFiles'}.", flush=True)


if __name__ == "__main__":
    main()
