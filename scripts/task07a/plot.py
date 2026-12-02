"""Reproduce the qualification figures using the Task 06b vector chart style."""

import argparse
import csv
import json
from pathlib import Path

from scripts.task06b.plot import chart


def rows(path):
    with path.open(newline="", encoding="utf-8") as file:
        return list(csv.DictReader(file))


def series(records, x, y):
    return [(float(row[x]), float(row[y])) for row in records]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    root = args.out
    figures = root / "figures"
    figures.mkdir(exist_ok=True)

    pure = rows(root / "pure_shear_comparison.csv")
    chart(figures, "pure_transverse_shear", "Pure transverse shear and reversal",
          "Engineering shear strain", "Shear stress (MPa)", [
              (axis.upper(), series([r for r in pure if r["case"].startswith("pure_" + axis)],
                                    f"strain_{axis}", f"stress_MPa_{axis}"))
              for axis in ("yz", "xz")
          ])
    mixed = rows(root / "mixed_loading_comparison.csv")
    chart(figures, "combined_yield_locus", "Combined transverse shear yield locus",
          "YZ shear stress (MPa)", "XZ shear stress (MPa)", [
              ("Virgin proportional rays", series([r for r in mixed if r["case"].startswith("locus/")],
                                                  "stress_MPa_yz", "stress_MPa_xz")),
              ("Nonproportional shear path", series([r for r in mixed if r["case"].startswith("combined_shear/")],
                                                    "stress_MPa_yz", "stress_MPa_xz")),
          ])
    history = [r for r in mixed if r["case"].startswith("nonproportional/")]
    chart(figures, "nonproportional_history", "Nonproportional five-component response",
          "Accepted strain target", "Stress (MPa)", [(name.upper(), [
              (i, float(row[f"stress_MPa_{name}"])) for i, row in enumerate(history)
          ]) for name in ("xx", "yy", "xy", "yz", "xz")])
    interaction = [r for r in mixed if r["case"].startswith("normal_shear_interaction/")]
    chart(figures, "normal_shear_interaction", "Normal stress changes under transverse shear",
          "YZ engineering strain", "Stress (MPa)", [
              (name.upper(), series(interaction, "strain_yz", f"stress_MPa_{name}"))
              for name in ("xx", "yy", "yz", "xz")
          ])
    tangents = rows(root / "tangent_schur_comparison.csv")
    matrices = [json.loads(r["native_matrix"]) for r in tangents if r["case"].startswith("nonproportional/")]
    chart(figures, "tangent_coupling", "Selected terms of the analytical tangent",
          "Accepted strain target", "Stress derivative (MPa)", [
              (label, [(i, matrix[j][k]) for i, matrix in enumerate(matrices)])
              for label, j, k in (("XX with YZ", 0, 3), ("YY with XZ", 1, 4), ("YZ with XZ", 3, 4))
          ])
    counts = rows(root / "root_iteration_statistics.csv")
    chart(figures, "root_iterations", "Native Newton correction distribution",
          "Corrections", "Plastic trials", [("S235", series(counts, "corrections", "frequency"))])
    timings = rows(root / "native_timing_summary.csv")
    workloads = (("elastic", "stress"), ("elastic", "tangent"), ("elastic", "combined"),
                 ("plastic", "stress"), ("plastic", "tangent"), ("plastic", "combined"),
                 ("plastic", "finalize"), ("history", "accepted_history"))
    chart(figures, "native_response_cost", "Native material-point operation costs",
          "Operation (index in REPRODUCE.md)", "Median ns per call or accepted step", [
              (label, [(i + 1, next(float(r["median_ns"]) for r in timings
                                   if (r["law"], r["workload"], r["operation"]) == (law, regime, op)))
                       for i, (regime, op) in enumerate(workloads)])
              for law, label in (("projected_3c_subspace", "3-component, subspace"),
                                 ("projected_5c_subspace", "5-component, subspace"),
                                 ("projected_5c_mixed", "5-component, mixed"))
          ])


if __name__ == "__main__":
    main()
