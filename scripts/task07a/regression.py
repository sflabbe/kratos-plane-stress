"""Reproduce the existing native, shell and contact controls in a fresh directory."""

import argparse
import csv
import json
import math
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
PYTHON = (sys.executable, "-u")


def json_file(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def csv_rows(path):
    with path.open(newline="", encoding="utf-8") as file:
        return list(csv.DictReader(file))


def compare_numeric(left, right):
    """Return max absolute difference, failing on structure or qualitative changes."""
    if isinstance(left, dict) and isinstance(right, dict):
        if left.keys() != right.keys():
            return math.inf
        return max((compare_numeric(left[key], right[key]) for key in left), default=0.)
    if isinstance(left, list) and isinstance(right, list):
        if len(left) != len(right):
            return math.inf
        return max((compare_numeric(a, b) for a, b in zip(left, right, strict=True)), default=0.)
    if left == right or str(left) == str(right):
        return 0.
    try:
        return abs(float(left) - float(right))
    except (ValueError, TypeError):
        return math.inf


class Regression:
    def __init__(self, out, work):
        self.out, self.work = out, work
        self.out.mkdir(parents=True, exist_ok=True)
        self.work.mkdir(parents=True, exist_ok=True)
        self.records = []
        self.comparisons = []

    def run(self, case, args, *, cwd=ROOT, env=None, expected=0):
        path = self.out / f"{case}.log"
        with path.open("w", encoding="utf-8") as file:
            file.write(f"$ cd {shlex.quote(str(cwd))} && {shlex.join(map(str, args))}\n")
            file.flush()
            status = subprocess.run(args, cwd=cwd, env=env, stdout=file, stderr=subprocess.STDOUT).returncode
            file.write(f"\nExit status: {status}, expected: {expected}\n")
        self.records.append(dict(case=case, exit=status, expected=expected, log=path.name))
        print(f"{case}: exit {status}, expected {expected}", flush=True)
        return status == expected

    def compare(self, name, actual, expected, tolerance=0.):
        error = compare_numeric(actual, expected)
        self.comparisons.append(dict(case=name, maximum_absolute=error if math.isfinite(error) else None,
                                     tolerance=tolerance, status="PASS" if error <= tolerance else "FAIL"))

    def deck(self, path, case):
        target = self.work / case
        shutil.copytree(path, target, dirs_exist_ok=True,
                        ignore=shutil.ignore_patterns("vtk_output", "results", "__pycache__", "*.log"))
        return target

    def stock(self):
        suites = {
            "native_3c": ("test_native", "test_reference", "test_canonical_native", "test_canonical_inputs"),
            "task03b": ("test_projected_qualification",),
            "task03b_1": ("test_projected_coverage_closure",),
            "task04": ("test_scientific_qualification",),
            "task05b": ("test_projected_combined_response", "test_projected_task05b_contracts"),
        }
        for case, modules in suites.items():
            self.run(case, [*PYTHON, "-m", "unittest", "-v", *(f"tests.{name}" for name in modules)])
        opt = ROOT / "results/constitutive_optimization/optimized"
        response = self.work / "responses.csv"
        if self.run("task05b_exact_responses", [*PYTHON, "scripts/task05b_dump_responses.py",
                                               "--laws", "projected,j2", "--out", response]):
            self.compare("05b_deterministic_responses", csv_rows(response), csv_rows(opt / "responses_optimized.csv"))
            shutil.copyfile(response, self.out / "replayed_05b_responses.csv")
        legacy_probe = Path(os.environ.get(
            "TASK07A_LEGACY_PROBE", Path(os.environ["KRATOS_INSTALL"]).parent / "task05b_probe_optimized"))
        initial = self.out / "replayed_05b_initial_state.csv"
        if self.run("task05b_native_initial_state", [legacy_probe, "--out", initial]):
            self.compare("05b_native_initial_state", csv_rows(initial), csv_rows(opt / "initial_state_optimized.csv"))
        controls = self.work / "section"
        controls.mkdir(exist_ok=True)
        observer = Path(os.environ.get("TASK07A_SECTION_OBSERVER", ROOT / ".build/task06b/observer"))
        env = os.environ.copy()
        env["PYTHONPATH"] += os.pathsep + os.pathsep.join(map(str, (observer, ROOT / "scripts/task06b")))
        for case, script in (("06a1_section", "section"), ("06a1_history", "history")):
            cmd = [*PYTHON, f"scripts/task06a1/{script}.py", controls]
            if script == "history":
                cmd.append(observer)
            self.run(case, cmd, env=env)
        archive = ROOT / "results/modern_shell_integration/coverage_closure"
        for file in sorted(controls.glob("*.csv")):
            if (archive / file.name).exists():
                self.compare(f"06a1/{file.name}", csv_rows(file), csv_rows(archive / file.name))
            shutil.copyfile(file, self.out / ("06a1_" + file.name))
        if self.run("06b_controls", [*PYTHON, "-m", "scripts.task07a.regression", "structural", self.out, self.work], env=env):
            archive = ROOT / "results/structural_benchmarks"
            for case, file in (("B02", "combined_membrane_bending"), ("P01", "plate_comparison")):
                previous = csv_rows(archive / f"{file}.csv")
                for detail in sorted(self.out.glob(f"primary_{case}_*_P_*.json")):
                    old = [row for row in previous if row["run"] == detail.stem]
                    data = json.loads(detail.read_text(encoding="utf-8"))
                    current = data[file]
                    trimmed = [{key: archived[key] for key in fresh}
                               for fresh, archived in zip(current, old, strict=True)]
                    self.compare(detail.stem, current, trimmed)

    def contact(self):
        env = os.environ.copy()
        env["CONTACT_ENV"] = "G"
        parent = Path(env["KRATOS_SOURCE"]).parent
        env["LD_PRELOAD"] = env.get("C01B_AB2", str(parent / "g01d/AB2.so"))
        env["C01B_G01D_TEST"] = env.get("C01B_G01D_TEST", str(parent / "g01d/AB2/kratos/tests/test_exact_integration.py"))
        paths = (Path(os.environ.get("TASK07A_CONTACT_OBSERVER", ROOT / ".build/taskc01b/observer")),
                 ROOT / "scripts/task06b")
        env["PYTHONPATH"] += os.pathsep + os.pathsep.join(map(str, paths))
        if not self.run("contact_provenance_G", [*PYTHON, "-m", "scripts.taskc01b.modern"], env=env):
            return
        archive = ROOT / "results/modern_shell_contact"
        for case in ("n01_full_quad", "e03_projected"):
            gallery = ROOT / "examples/contact_structural_mechanics/modern_shell_validation"
            target = self.deck(gallery / case, case)
            detail = self.out / f"C01b_{case}.json"
            if self.run("C01b_" + case, [*PYTHON, "-m", "scripts.taskc01b.observe",
                        archive / "benchmark_definitions.json", case, detail], cwd=target, env=env):
                old = ROOT / ".build/taskc01b" / f"G_{case}.json"
                if old.is_file():
                    keys = ("status", "case", "pair_geometry", "pair_steps", "responses", "layers", "pressure")
                    actual, expected = (json.loads(path.read_text(encoding="utf-8")) for path in (detail, old))
                    for data in (actual, expected):
                        data["responses"] = [{k: v for k, v in row.items() if k != "evaluation_seconds"}
                                             for row in data["responses"]]
                    self.compare(case, {key: actual[key] for key in keys}, {key: expected[key] for key in keys})
        case = "c_material_projected"
        target = self.deck(ROOT / "examples/contact_structural_mechanics/contact_qualification" / case, case)
        for mode, expected_status in (("standard", 0), ("guarded", 2)):
            detail = self.out / f"C02_{case}_{mode}.json"
            if self.run("C02_" + mode, [*PYTHON, "-m", "scripts.taskc02.lifecycle", mode, detail],
                        cwd=target, env=env, expected=expected_status):
                old = ROOT / ".build/taskc02" / f"C_material_projected_{mode}.json"
                actual = json.loads(detail.read_text(encoding="utf-8"))
                self.compare("C02_" + mode + "/termination", actual["termination"],
                             "completed" if mode == "standard" else "unaccepted_step")
                if old.is_file():
                    historical = json.loads(old.read_text(encoding="utf-8"))
                    historical.setdefault("isolated_commits", [])
                    self.compare("C02_" + mode + "/trace", actual, historical)

    def close(self):
        status = all(row["exit"] == row["expected"] for row in self.records)
        status &= all(row["status"] == "PASS" for row in self.comparisons)
        json_file(self.out / "summary.json", dict(status="PASS" if status else "FAIL",
                                                 executions=self.records, comparisons=self.comparisons))
        return status


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("group", choices=("stock", "contact", "structural"))
    parser.add_argument("out", type=Path)
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    if args.group == "structural":
        from scripts.task06b.run import run_id, run_one, specs
        for spec in specs("linear"):
            if spec[1] in ("B02", "P01") and spec[3] == "P":
                run_one(args.work / run_id(spec), args.out, spec)
        return
    campaign = Regression(args.out.resolve(), args.work.resolve())
    try:
        getattr(campaign, args.group)()
    finally:
        passed = campaign.close()
    if not passed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
