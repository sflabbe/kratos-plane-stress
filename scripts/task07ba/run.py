"""Run and record the bounded numerical design campaigns."""
import argparse
from collections import Counter
from contextlib import ExitStack
import csv
import json
import math
import os
from pathlib import Path
import platform
import subprocess
import sys

import numpy as np

from scripts.task07a.package import digest, json_file
from scripts.task07a.build import REVISION, STOCK_CORE


class Evidence:
    def __init__(self, path, stack):
        self.path = path
        self.stack = stack
        self.tables = {}
        self.rows = Counter()
        self.checks = {}
        self.failures = []

    def add(self, table, **row):
        if table not in self.tables:
            stream = self.stack.enter_context((self.path / f"{table}.csv").open("w", newline="", encoding="utf-8"))
            writer = self.tables[table] = csv.DictWriter(stream, row.keys(), lineterminator="\n")
            writer.writeheader()
        self.tables[table].writerow({
            key: json.dumps(np.asarray(value).tolist(), separators=(",", ":"), allow_nan=False)
            if isinstance(value, (np.ndarray, list, tuple)) else value
            for key, value in row.items()
        })
        self.rows[table] += 1

    def check(self, name, error, tolerance):
        error = float(error)
        ratio = error / tolerance if tolerance else error
        acceptable = math.isfinite(error) and error <= tolerance
        data = self.checks.setdefault(name, dict(maximum_error=0., maximum_fraction_of_tolerance=0., count=0, failed=0))
        data["maximum_error"] = max(data["maximum_error"], error)
        data["maximum_fraction_of_tolerance"] = max(data["maximum_fraction_of_tolerance"], ratio)
        data["count"] += 1
        data["failed"] += not acceptable
        if not acceptable:
            self.failures.append((name, error, tolerance))


def provenance():
    source = os.environ["KRATOS_SOURCE"]
    install = Path(os.environ["KRATOS_INSTALL"])
    stage = Path(os.environ["TASK07A_STAGE"])
    head = subprocess.check_output(["git", "-C", source, "rev-parse", "HEAD"], text=True).strip()
    assert head == REVISION and not os.getenv("LD_PRELOAD")
    maps = Path("/proc/self/maps").read_text().splitlines()
    libraries = {Path(line.split()[-1]) for line in maps if "/libKratos" in line or "KratosShellConstitutiveLawsApplication.cpython" in line}
    fingerprints = {p.name: dict(path=str(p), sha256=digest(p)) for p in sorted(libraries)}
    assert fingerprints["libKratosCore.so"]["sha256"] == STOCK_CORE
    expected = json.loads(Path("results/five_component_qualification/metadata.json").read_text(encoding="utf-8"))
    assert {v["sha256"] for v in fingerprints.values()} >= set(expected["loaded_libraries"].values())
    return dict(kratos_revision=head, build_type="Release", source=source, install=str(install), stage=str(stage),
                source_status=subprocess.check_output(["git", "-C", source, "status", "--short"], text=True),
                python=sys.version, numpy=np.__version__, platform=platform.platform(), loaded_libraries=fingerprints,
                omp_num_threads=os.environ["OMP_NUM_THREADS"], material="S235", thickness_mm=2, mixed_thickness_points=17)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign", choices=("material", "elements"))
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    limits = json.loads((args.out / "acceptance_metrics.json").read_text(encoding="utf-8"))
    with ExitStack() as stack:
        sink = Evidence(args.out, stack)
        if args.campaign == "material":
            from . import section, shear
            json_file(args.out / "metadata.json", provenance())
            print("analytical shear and quadrature", flush=True)
            shear.run(sink, limits)
            print("native proportional shear", flush=True)
            section.proportional(sink, limits)
            print("native zero-shear subspace", flush=True)
            section.zero_shear(sink, limits)
            section.mixed(sink, limits)
            print("native size scaling and mixed thickness refinement", flush=True)
            section.stabilized(sink, limits)
            section.mixed_refinement(sink)
        else:
            from . import elements
            data = provenance()
            data["probe"] = dict(path=elements.probe.__file__, sha256=digest(Path(elements.probe.__file__)))
            json_file(args.out / "element_environment.json", data)
            elements.run(sink, limits)
        status = "FAIL" if sink.failures else "PASS"
        json_file(args.out / f"{args.campaign}_summary.json", dict(status=status, tables=dict(sink.rows), checks=sink.checks))
        print(f"{args.campaign}: {status}, {sum(sink.rows.values())} rows", flush=True)
        if sink.failures:
            print(f"{len(sink.failures)} failed checks")
            worst = sorted(sink.failures, key=lambda item: item[1] / item[2] if item[2] else math.inf)
            for error in worst[-20:]:
                print(error)
            sys.exit(1)


if __name__ == "__main__":
    main()
