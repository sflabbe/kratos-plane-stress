"""Run the compiled native timing probe three times and summarise it.

The probe measures the actual compiled section responses with rotated execution
order, warm-up and fixed thread settings. Timings are recorded per call and
summarised as median and interquartile dispersion.
"""

import argparse
import csv
import json
import os
from pathlib import Path
import statistics
import subprocess

from scripts.task07a.package import json_file

OPERATIONS = ("resultant_only", "tangent_only", "combined", "finalize", "accepted_update")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    out = args.out
    limits = json.loads((out / "acceptance_metrics.json").read_text(encoding="utf-8"))
    stage = Path(os.environ["TASK07BB_STAGE"])
    binary = stage / "task07bb_atomic_probe"
    log_path = out / "logs/native_timing.log"
    rows = []
    with log_path.open("w", encoding="utf-8") as log:
        log.write(f"OMP_NUM_THREADS={os.environ.get('OMP_NUM_THREADS')}\n")
        log.write(f"OPENBLAS_NUM_THREADS={os.environ.get('OPENBLAS_NUM_THREADS')}\n")
        cpu = min(os.sched_getaffinity(0))
        log.write(f"CPU affinity: {cpu}\n")
        for run in range(3):
            environment = dict(os.environ, TASK07BB_RUN=str(run), TASK07BB_ITERATIONS="2000")
            command = ["taskset", "-c", str(cpu), str(binary), "timing", str(out)]
            log.write("$ " + " ".join(command) + "\n")
            log.flush()
            subprocess.run(command, env=environment, check=True, stdout=log,
                           stderr=subprocess.STDOUT)
            with (out / f"native_timing_raw_run{run}.csv").open(newline="",
                                                                encoding="utf-8") as stream:
                rows.extend(csv.DictReader(stream))

    with (out / "native_timing_raw.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    grouped = {}
    for row in rows:
        key = (row["law"], int(row["thickness_points"]), row["operation"])
        grouped.setdefault(key, []).append(float(row["ns_per_call"]))
    summary = []
    for (law, points, operation), values in sorted(grouped.items()):
        values.sort()
        median = statistics.median(values)
        summary.append(dict(
            law=law, thickness_points=points, operation=operation, runs=len(values),
            median_ns=median, minimum_ns=min(values), maximum_ns=max(values),
            dispersion=(max(values) - min(values)) / median if median else 0.0,
            ns_per_layer=median / points))
    with (out / "native_timing_summary.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, list(summary[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(summary)

    native = {(row["thickness_points"], row["operation"]): row["median_ns"]
              for row in summary if row["law"] == "native"}
    legacy = {(row["thickness_points"], row["operation"]): row["median_ns"]
              for row in summary if row["law"] == "legacy"}
    ratios = {f"{points}_{operation}": native[(points, operation)] /
              legacy[(points, operation)]
              for points, operation in native if (points, operation) in legacy}
    json_file(out / "native_timing_metadata.json", dict(
        probe=str(binary), iterations_per_measurement=2000, runs=3,
        thread_settings={key: os.environ.get(key) for key in
                         ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")},
        cpu_affinity_min=cpu,
        native_over_legacy_ratio=ratios,
        note=("native and legacy sections do not implement identical transverse-shear "
              "physics; the ratio characterises computational cost only")))
    print("timing rows", len(rows))
    worst = max(row["dispersion"] for row in summary)
    print("median dispersion", round(worst, 4))


if __name__ == "__main__":
    main()
