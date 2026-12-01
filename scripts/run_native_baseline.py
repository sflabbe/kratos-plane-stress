"""Run Task 03a native suites and original launchers in separate processes."""
import argparse
import ast
import json
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import tempfile


ROOT = Path(__file__).resolve().parents[1]
TEST_MODULES = ("tests.test_native", "tests.test_canonical_native", "tests.test_contact_canonical_native")
GALLERIES = (
    ROOT / "examples/structural_mechanics/validation",
    ROOT / "examples/contact_structural_mechanics/validation",
)


def run(arguments, cwd=ROOT, observe=False):
    command = [sys.executable, "-X", "faulthandler", "-u", *arguments]
    print(f"\n$ cd {shlex.quote(str(cwd))} && {shlex.join(command)}", flush=True)
    result = subprocess.run(command, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            text=True, errors="replace")
    print(result.stdout, end="")
    print(f"Exit code: {result.returncode}", flush=True)
    record = {"exit_code": result.returncode}
    if observe:
        prefix = "BASELINE_OBSERVATION "
        record["observations"] = [json.loads(line[len(prefix):])
                                  for line in result.stdout.splitlines() if line.startswith(prefix)]
    return record


def main(output):
    results = {"suites": {}, "isolated_test_native": {}, "cases": {}}
    for module in TEST_MODULES:
        results["suites"][module] = run(["-m", "unittest", "-v", module])

    if results["suites"]["tests.test_native"]["exit_code"]:
        suite = ast.parse((ROOT / "tests/test_native.py").read_text())
        test_class = next(node for node in suite.body if isinstance(node, ast.ClassDef)
                          and node.name == "TestNative")
        for node in test_class.body:
            if isinstance(node, ast.FunctionDef) and node.name.startswith("test_"):
                name = f"tests.test_native.TestNative.{node.name}"
                results["isolated_test_native"][node.name] = run(["-m", "unittest", "-v", name])

    with tempfile.TemporaryDirectory(prefix="task03a-") as workdir:
        for gallery in GALLERIES:
            for case in sorted(gallery.iterdir()):
                source = case / "source"
                if not (source / "MainKratos.py").is_file():
                    continue
                dest = Path(workdir) / case.name
                shutil.copytree(source, dest, ignore=shutil.ignore_patterns("vtk_output", "__pycache__"))
                record = run(["MainKratos.py"], dest)
                if gallery == GALLERIES[1]:
                    record["contact_observer"] = run(["-m", "tests.observe_contact_baseline"], dest, observe=True)
                results["cases"][case.name] = record

    output.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    return any(record["exit_code"] for group in results.values() for record in group.values())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    sys.exit(main(args.output))
