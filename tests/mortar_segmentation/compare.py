"""Compare the native diagnostic CSV with the existing independent polygon clipper."""
import argparse
import csv
import json
from pathlib import Path

from tests.test_stock_shell_contact import AREA_TOL, overlap_area


def projected_polygon(points, frame):
    xyz = json.loads(points)
    if frame == "2":
        xy = [(0.6*x + 0.8*y, -0.48*x + 0.36*y + 0.8*z) for x, y, z in xyz]
    else:
        xy = [(x, y) for x, y, _ in xyz]
    twice_signed_area = sum(x*y_next - y*x_next
                            for (x, y), (x_next, y_next) in zip(xy, xy[1:] + xy[:1]))
    return xy if twice_signed_area > 0 else xy[::-1]


def compare(raw_path, comparison_path):
    with raw_path.open(newline="") as raw, comparison_path.open("w", newline="") as result:
        rows = csv.DictReader(raw)
        writer = csv.DictWriter(result, [*rows.fieldnames, "polygon_reference_mm2",
                                           "cell_error_mm2", "weight_error_mm2"])
        writer.writeheader()
        for row in rows:
            slave = projected_polygon(row["slave_xyz"], row["frame"])
            master = projected_polygon(row["master_xyz"], row["frame"])
            reference = overlap_area(slave, master)
            if abs(reference - float(row["analytical_mm2"])) > AREA_TOL:
                raise ValueError(f"{row['fixture']} polygon area {reference} disagrees with analytical area")
            writer.writerow(dict(row, polygon_reference_mm2=reference,
                                 cell_error_mm2=float(row["cell_area_mm2"]) - reference,
                                 weight_error_mm2=float(row["weight_sum_mm2"]) - reference))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path)
    parser.add_argument("comparison", type=Path)
    args = parser.parse_args()
    compare(args.raw, args.comparison)
