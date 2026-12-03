"""Verify the fresh pinned C1 replay at its archived tolerances."""

import argparse
import math
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

from scripts.task07bc1a.collect import baseline, rows, table


def verify(out, native):
    results = Path("results")
    audit = results/"mitc4_consistency_audit"
    archive = results/"five_component_element_qualification"
    with TemporaryDirectory() as work:
        work = Path(work)
        shutil.copyfile(audit/"enhanced_rank_diagnostics.csv", work/"enhanced_rank_diagnostics.csv")
        checks = baseline(work, native)
        shutil.copytree(work/"native", out/"baseline_native", dirs_exist_ok=True)
    for filename in ("condensed_tangent_comparison.csv", "condensed_fd_columns.csv"):
        actual = rows(native/"P05"/filename)
        names = {row["case"] for row in actual}
        reference = [row for row in rows(archive/filename) if row["case"] in names]
        assert actual and len(reference) == len(actual)
        for i, (reference_row, actual_row) in enumerate(zip(reference, actual, strict=True)):
            for name, value in actual_row.items():
                archived_value = reference_row[name]
                try:
                    same = math.isclose(float(value), float(archived_value), rel_tol=2e-8, abs_tol=5e-12)
                except ValueError:
                    same = value == archived_value
                assert same, (filename, i, name, value, archived_value)
        checks.append(dict(reproducer="C1", case="P05", metric=filename,
                           archived=len(reference), fresh=len(actual), status="REPRODUCED"))
    assert all(row["status"] == "REPRODUCED" for row in checks)
    table(out/"baseline_reproduction.csv", checks)
    for phase in ("before", "after"):
        shutil.copyfile(native/f"mapped_{phase}.json", out/f"baseline_mapped_{phase}.json")
    for name in ("replica_inputs.json", "reproduction_inputs.json"):
        shutil.copyfile(audit/name, out/f"archived_{name}")
    print(f"Verified {len(checks)} baseline comparisons")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("native", type=Path)
    args = parser.parse_args()
    verify(args.out, args.native)
