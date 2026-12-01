"""Compare the composed rotation/translation sweep without changing its area bounds."""
import argparse
from collections import Counter, defaultdict
import csv
import json
import math
from pathlib import Path

from tests.mortar_segmentation.compare_fixed import (
    EPS, IDENTITY, INPUT, MEASUREMENT, area_3d, clip_polygon, geometry, measure,
)


MODES = ("stock", "A", "AB")


def compare(directory, modes=MODES, output=None):
    output = directory if output is None else output
    runs = []
    for mode in modes:
        with (directory / f"{mode}-rotated.csv").open(newline="") as stream:
            runs.append(list(csv.DictReader(stream)))
    configurations = defaultdict(set)
    summaries = defaultdict(Counter)
    refs = {}
    with (output / "rotation_translation_comparison.csv").open("w", newline="") as stream:
        writer = None
        for rows in zip(*runs, strict=True):
            first = rows[0]
            key = tuple(first[field] for field in IDENTITY)
            offset = first["offset"]
            repeat = tuple(first[field] for field in MEASUREMENT)
            assert repeat not in configurations[key]
            configurations[key].add(repeat)
            if key not in refs:
                refs[key] = geometry(first, "rotated-translated")
            expected = refs[key]
            ideal, represented, tolerance, length, _, _, slave, master, relative = expected
            polygon = clip_polygon(slave, master)
            record = {field: first[field] for field in IDENTITY + MEASUREMENT}
            record.update(ideal=ideal, represented=represented, input_area_change=represented-ideal,
                          area_bound=tolerance, represented_vertices=len(set(polygon)))
            for row, mode in zip(rows, modes):
                assert all(row[field] == first[field] for field in IDENTITY + MEASUREMENT + INPUT)
                data = measure(row, expected, "rotated-translated")
                areas = [area_3d([relative(v[0]) for v in cell]) for cell, _ in json.loads(row["cells"])]
                zero = sum(area == 0 for area in areas)
                thin = sum(0 < area <= 8*EPS*length**2 for area in areas)
                slivers = sum(8*EPS*length**2 < area <= math.sqrt(EPS)*length**2 for area in areas)
                calc = data["relative_cell_area_mm2"]
                mapped = data["cell_area_mm2"]
                weight = data["weight_sum_mm2"]
                weights = [float(q[2]) for q in json.loads(row["quadrature"])]
                errors = {"segmentation_error": calc-represented, "final_map_error": mapped-calc,
                          "quadrature_error": weight-mapped}
                data.update(**errors, zero_relative_cells=zero, roundoff_area_cells=thin,
                            positive_thin_cells=slivers,
                            nonfinite_weights=sum(not math.isfinite(w) for w in weights),
                            nonpositive_weights=sum(w <= 0 for w in weights))
                record.update({f"{mode}_{field}": value for field, value in data.items()})
                summary = summaries[offset, mode]
                summary["rows"] += 1
                for flag in ("area", "agreement", "flags", "weights", "cells", "belonging"):
                    summary[flag + "_failed_rows"] += 1 - data[flag + "_ok"]
                summary["failed_rows"] += data["status"] != "PASS"
                summary["nonfinite_rows"] += not math.isfinite(weight)
                summary["positive_thin_rows"] += bool(slivers)
                for name, value in dict(errors, input_area_change=represented-ideal).items():
                    if math.isfinite(value):
                        summary["max_abs_" + name] = max(summary["max_abs_" + name], abs(value))
            if writer is None:
                writer = csv.DictWriter(stream, fieldnames=list(record))
                writer.writeheader()
            writer.writerow(record)
    assert len(configurations) == 102 and all(len(repeats) == 6 for repeats in configurations.values())
    summary = {"geometry_configurations": len(configurations),
               "measurement_rows_per_implementation": len(runs[0]), "offsets": {}}
    for (offset, mode), counts in summaries.items():
        summary["offsets"].setdefault(offset, {})[mode] = dict(counts)
    (output / "rotation_translation_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--modes", nargs="+", default=MODES)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    compare(args.directory, args.modes, args.output)
