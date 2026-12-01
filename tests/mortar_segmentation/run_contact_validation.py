"""Run each upstream validation-only contact test in its own process."""
import argparse
from collections import Counter
import json
from pathlib import Path
import subprocess
import sys
import unittest

from test_ContactStructuralMechanicsApplication import AssembleTestSuites


def cases(suite):
    for test in suite:
        if isinstance(test, unittest.TestSuite):
            yield from cases(test)
        else:
            yield test.id()


def main(logs, output):
    suites = AssembleTestSuites()
    nightly = set(cases(suites["nightly"]))
    validation = list(dict.fromkeys(cases(suites["validation"])))
    logs.mkdir(parents=True, exist_ok=True)
    records = {}
    for test in validation:
        if test in nightly:
            continue
        command = [sys.executable, "-X", "faulthandler", "-u", "-m", "unittest", "-v", test]
        path = logs / f"{test}.log"
        with path.open("w", encoding="utf-8") as log:
            result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT)
        records[test] = result.returncode
        print(f"{result.returncode:4} {test}", flush=True)
        if result.returncode:
            print("\n".join(path.read_text(encoding="utf-8", errors="replace").splitlines()[-45:]), flush=True)
    print(dict(Counter(records.values())))
    output.write_text(json.dumps(records, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("logs", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    main(args.logs, args.output)
