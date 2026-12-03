"""Compile and run the Task 07b-B verification-only C++ probe.

The probe is compiled with the recorded pinned Release compile command of the
application, linked only against the staged application libraries and the
unchanged pinned Kratos libraries, and executed in a separate process.
"""

import argparse
import hashlib
import json
import os
from pathlib import Path
import shlex
import subprocess

SOURCE = "shell_constitutive_laws_application.cpp"
PROBE = "task07bb_atomic_probe.cpp"


def run(argv, log, cwd=None, env=None):
    log.write("$ " + shlex.join(map(str, argv)) + "\n")
    log.flush()
    subprocess.run(argv, cwd=cwd, env=env, check=True, stdout=log, stderr=subprocess.STDOUT)


def compile_command(entry, repository, probe, output):
    application = repository / "applications/ShellConstitutiveLawsApplication"
    old_application = Path(entry["file"]).parent
    arguments = [argument.replace(str(old_application), str(application))
                 for argument in shlex.split(entry["command"])]
    command, skip = [], False
    for argument in arguments:
        if skip:
            skip = False
            continue
        if argument in ("-o", "-c", "-MF", "-MT"):
            skip = True
            continue
        if argument.startswith(("-MD", "-MMD", "-MP")):
            continue
        command.append(argument)
    command += ["-c", str(probe), "-o", str(output)]
    return command


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--work", type=Path)
    args = parser.parse_args()
    repository = Path(__file__).resolve().parents[2]
    stage = Path(os.environ["TASK07BB_STAGE"])
    install = Path(os.environ["KRATOS_INSTALL"])
    build = Path(os.environ["KRATOS_BUILD"])
    out = args.out
    (out / "logs").mkdir(parents=True, exist_ok=True)
    entries = json.loads((build / "compile_commands.json").read_text())
    entry = next(item for item in entries
                 if Path(item["file"]).name == SOURCE
                 and "/applications/ShellConstitutiveLawsApplication/" in item["file"])
    work = args.work.resolve() if args.work else stage
    work.mkdir(parents=True, exist_ok=True)
    output = work / "task07bb_atomic_probe.o"
    binary = work / "task07bb_atomic_probe"
    log_path = out / "logs/native_atomic_probe.log"
    with log_path.open("w", encoding="utf-8") as log:
        run(compile_command(entry, repository, repository / "bench" / PROBE, output), log)
        libraries = ("KratosShellConstitutiveLawsCore", "KratosStructuralMechanicsCore",
                     "KratosConstitutiveLawsCore", "KratosCore")
        link = ["g++", "-O2", "-std=c++20", "-fopenmp", str(output), "-o", str(binary),
                f"-L{stage}", f"-L{install / 'libs'}"]
        link += [f"-l{name}" for name in libraries]
        link += [f"-Wl,-rpath,{stage}:{install / 'libs'}"]
        run(link, log)
        for path in (binary, stage / "libKratosShellConstitutiveLawsCore.so",
                     install / "libs/libKratosCore.so"):
            digest = hashlib.sha256(path.read_bytes()).hexdigest()
            log.write(f"{digest}  {path}\n")
        run(["ldd", str(binary)], log)
        log.write("\n")
        log.flush()
        subprocess.run([str(binary), str(out)], check=True,
                       stdout=log, stderr=subprocess.STDOUT)
        log.write("\nprobe completed\n")


if __name__ == "__main__":
    main()
