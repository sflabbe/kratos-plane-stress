"""Portable evidence sink for Task 07b-B.

Rows are buffered per table and written with the union of their keys, so a table
may mix row shapes (for example block-wise and assembled tangent rows) without
losing fields. Checks accumulate maximum errors and failure counts.
"""

import csv
import json
import math
from collections import Counter
from pathlib import Path

import numpy as np


def json_ready(value):
    if isinstance(value, (np.ndarray, list, tuple)):
        return json.dumps(np.asarray(value).tolist(), separators=(",", ":"))
    if isinstance(value, (np.bool_, bool)):
        return bool(value)
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.floating):
        return float(value)
    if isinstance(value, float) and not math.isfinite(value):
        return ""
    return value


class Evidence:
    """Collects numeric evidence tables and pass/fail checks."""

    def __init__(self, path):
        self.path = Path(path)
        self.path.mkdir(parents=True, exist_ok=True)
        self.tables = {}
        self.rows = Counter()
        self.checks = {}
        self.failures = []

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc, traceback):
        self.flush()

    def add(self, table, **row):
        self.tables.setdefault(table, []).append(row)
        self.rows[table] += 1

    def check(self, name, error, tolerance):
        error = float(error)
        ratio = error / tolerance if tolerance else error
        acceptable = math.isfinite(error) and error <= tolerance
        data = self.checks.setdefault(name, dict(maximum_error=0.0, maximum_fraction_of_tolerance=0.0,
                                                 count=0, failed=0, tolerance=tolerance))
        data["maximum_error"] = max(data["maximum_error"], error)
        data["maximum_fraction_of_tolerance"] = max(data["maximum_fraction_of_tolerance"], ratio)
        data["count"] += 1
        data["failed"] += not acceptable
        if not acceptable:
            self.failures.append((name, error, tolerance))
        return acceptable

    def flush(self):
        for table, rows in self.tables.items():
            keys = []
            for row in rows:
                for key in row:
                    if key not in keys:
                        keys.append(key)
            with (self.path / f"{table}.csv").open("w", newline="", encoding="utf-8") as stream:
                writer = csv.DictWriter(stream, keys, lineterminator="\n")
                writer.writeheader()
                for row in rows:
                    writer.writerow({key: json_ready(row.get(key, "")) for key in keys})

    def summary(self, name):
        return dict(status="FAIL" if self.failures else "PASS", campaign=name,
                    tables=dict(self.rows), checks=self.checks)
