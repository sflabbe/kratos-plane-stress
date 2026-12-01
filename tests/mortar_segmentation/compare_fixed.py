"""Compare native G01b runs against analytical and represented-input geometry."""
import argparse
from collections import Counter, defaultdict
import csv
from fractions import Fraction
import json
import math
from pathlib import Path


EPS = math.ulp(1.0)
ORDERS = {1: 1, 2: 3, 4: 6}
IDENTITY = ("fixture", "slave_shift", "master_shift", "exchange", "frame",
            "separation_mm", "scale", "offset", "zero_factor")
MEASUREMENT = ("t_belong", "order")
CHECKS = ("area", "agreement", "flags", "weights", "cells", "belonging")
INPUT = ("slave_xyz", "master_xyz", "slave_normal", "master_normal")
ORIGINAL_CODES = {"G01": {5, 2106, 21106}, "G02": {1, 4, 10106}, "G03": {0, 1, 5, 6}}


def edges(points):
    return zip(points, points[1:] + points[:1])


def cross(a, b, p):
    return (b[0]-a[0])*(p[1]-a[1]) - (b[1]-a[1])*(p[0]-a[0])


def area2(points):
    return sum(a[0]*b[1] - a[1]*b[0] for a, b in edges(points))


def clip_polygon(slave, master):
    """Clip with exact arithmetic on the binary values in the input."""
    polygon = list(slave)
    if area2(master) < 0:
        master = master[::-1]
    for a, b in edges(master):
        result = []
        for p, q in edges(polygon):
            dp, dq = cross(a, b, p), cross(a, b, q)
            if (dp < 0) != (dq < 0):
                result.append(tuple((dq*x - dp*y)/(dq-dp) for x, y in zip(p, q)))
            if dq >= 0:
                result.append(q)
        polygon = result
    return polygon


def represented_area(slave, master):
    return float(abs(area2(clip_polygon(slave, master))) / 2)


def projector(origin, frame):
    origin = tuple(map(Fraction, origin))
    if frame == "2":
        # The archived rotation has these two in-plane unit axes.
        xi = (Fraction(3, 5), Fraction(4, 5), 0)
        eta = (Fraction(-12, 25), Fraction(9, 25), Fraction(4, 5))
    else:
        xi, eta = (1, 0, 0), (0, 1, 0)

    def project(p):
        relative = tuple(Fraction(v) - o for v, o in zip(p, origin))
        return tuple(sum(a*b for a, b in zip(relative, axis)) for axis in (xi, eta))

    return project


def on_segment(p, a, b, tolerance):
    length = math.dist(a, b)
    if not length:
        return False
    if abs(cross(a, b, p)) > tolerance*length:
        return False
    return all(min(x, y)-tolerance <= q <= max(x, y)+tolerance for q, x, y in zip(p, a, b))


def valid_code(p, code, slave, master, tolerance):
    nodes = slave + master
    if 0 <= code < len(nodes):
        return math.dist(p, nodes[code]) <= tolerance

    code -= len(nodes)
    s, s_next, m, m_next = ((code // 10**i) % 10 for i in range(1, 5))
    if code <= 0 or code % 10 or code >= 100000:
        return False
    if s >= len(slave) or m >= len(master):
        return False
    if s_next != (s + 1) % len(slave) or m_next != (m + 1) % len(master):
        return False
    a, b, c, d = slave[s], slave[s_next], master[m], master[m_next]
    det = (b[0]-a[0])*(d[1]-c[1]) - (b[1]-a[1])*(d[0]-c[0])
    return (abs(det) > 8*EPS*math.dist(a, b)*math.dist(c, d)
            and on_segment(p, a, b, tolerance) and on_segment(p, c, d, tolerance))


def relative_mapping(slave_xyz):
    """Evaluate the slave shape functions after removing the global origin."""
    points = [[v-o for v, o in zip(p, slave_xyz[0])] for p in slave_xyz]

    def map_point(local):
        x, y, _ = local
        if len(points) == 3:
            shapes = (1-x-y, x, y)
        else:
            shapes = ((1-x)*(1-y)/4, (1+x)*(1-y)/4, (1+x)*(1+y)/4, (1-x)*(1+y)/4)
        return tuple(math.fsum(w*v for w, v in zip(shapes, component)) for component in zip(*points))

    return map_point


def area_3d(points):
    a, b, c = points
    u, v = tuple(y-x for x, y in zip(a, b)), tuple(y-x for x, y in zip(a, c))
    return math.hypot(*(u[i-2]*v[i-1]-u[i-1]*v[i-2] for i in range(3))) / 2


def geometry(row, sweep):
    slave_xyz, master_xyz = (json.loads(row[side + "_xyz"]) for side in ("slave", "master"))
    project = projector(slave_xyz[0], row["frame"])
    slave, master = ([project(p) for p in face] for face in (slave_xyz, master_xyz))
    represented = represented_area(slave, master)
    ideal = float(row["analytical_mm2"])
    fixture = row["fixture"]
    length = max(math.dist(a, b) for face in (slave, master) for a, b in edges(face))
    # Physical mapping expands a sum of shape-weighted global node coordinates.
    ulp = max(math.ulp(x) for p in slave_xyz + master_xyz for x in p)
    tolerance = 64*EPS*length**2 + 8*ulp*length
    if fixture in ("thin", "thin-shifted"):
        height = float(slave[1][1] - slave[0][1])
        width = represented / height
        tolerance = 4*EPS*(height / width)**2*represented + 8*ulp*height
    if sweep == "archived":
        tolerance = 1e-8
        if abs(represented - ideal) > tolerance:
            raise ValueError(f"{fixture} represented reference disagrees with archive")
    return ideal, represented, tolerance, length, ulp, project, slave, master, relative_mapping(slave_xyz)


def measure(row, expected, sweep):
    ideal, represented, tolerance, length, ulp, project, slave, master, local_map = expected
    intersects = ideal > 0
    cells, quad = (json.loads(row[field]) for field in ("cells", "quadrature"))
    cell_area, weight_sum = (float(row[field]) for field in ("cell_area_mm2", "weight_sum_mm2"))
    areas_relative = [area_3d([local_map(vertex[0]) for vertex in vertices]) for vertices, _ in cells]
    all_areas = (cell_area, weight_sum, math.fsum(areas_relative))
    area_ok = all(abs(area - represented) <= tolerance for area in all_areas)
    if sweep == "archived" or (sweep == "extended" and row["fixture"] in ("G01", "G02", "G03")):
        area_ok = area_ok and all(abs(area - ideal) <= 1e-8 for area in all_areas)
    weights_ok = len(quad) == len(cells)*ORDERS[int(row["order"])] and all(
        math.isfinite(float(q[2])) and float(q[2]) > 0 for q in quad)
    codes = set()
    belong_ok = True
    if row["t_belong"] == "1":
        codes = {v[2] for vertices, _ in cells for v in vertices}
        belong_ok = all(valid_code(project(v[1]), v[2], slave, master, 64*EPS*length + 8*ulp)
                        for vertices, _ in cells for v in vertices)
        if sweep == "archived" and all(float(row[field]) == 0 for field in
                                       ("slave_shift", "master_shift", "exchange", "frame", "separation_mm")):
            belong_ok = belong_ok and codes == ORIGINAL_CODES[row["fixture"]]
    # Compare areas from the returned vertices both before and after the global map.
    answers = {
        "area": area_ok,
        "agreement": abs(cell_area - weight_sum) <= tolerance,
        "flags": (row["cell_intersects"], row["quadrature_intersects"]) == (str(int(intersects)),)*2,
        "weights": weights_ok and bool(quad) == intersects,
        "cells": bool(cells) == intersects and all(
            min(area, float(cell[1])) > 8*EPS*length**2 for area, cell in zip(areas_relative, cells)),
        "belonging": belong_ok,
    }
    return {
        "cell_area_mm2": cell_area, "relative_cell_area_mm2": all_areas[2], "weight_sum_mm2": weight_sum,
        "cell_count": len(cells), "point_count": len(quad),
        "cell_intersects": row["cell_intersects"], "quadrature_intersects": row["quadrature_intersects"],
        "min_weight": min((float(q[2]) for q in quad), default=0.0),
        "min_cell_area_mm2": min((float(c[1]) for c in cells), default=0.0),
        "vertex_codes": "|".join(str(code) for code in sorted(codes)),
        **{check + "_ok": int(passed) for check, passed in answers.items()},
        "status": "PASS" if all(answers.values()) else "FAIL",
    }


def compare(directory, output, modes):
    summary = {}
    groups = defaultdict(Counter)
    with output.open("w", newline="") as result:
        writer = None
        for sweep in ("archived", "extended"):
            runs = {}
            references = {}
            for mode in modes:
                path = directory / f"{mode}-{sweep}.csv"
                with path.open(newline="") as raw:
                    runs[mode] = list(csv.DictReader(raw))
            per_mode = {}
            measurements = defaultdict(set)
            for rows in zip(*runs.values(), strict=True):
                first = rows[0]
                key = tuple(first.get(field, "") for field in IDENTITY)
                repeat = tuple(first[field] for field in MEASUREMENT)
                if repeat in measurements[key]:
                    raise ValueError(f"Duplicate measurement for {sweep} {key} {repeat}")
                measurements[key].add(repeat)
                if key not in references:
                    references[key] = geometry(first, sweep)
                expected = references[key]
                output_row = dict(zip(IDENTITY + MEASUREMENT, key + repeat))
                output_row.update(sweep=sweep, analytical_mm2=expected[0], represented_mm2=expected[1],
                                  area_bound_mm2=expected[2])
                for mode, row in zip(modes, rows):
                    if tuple(row.get(field, "") for field in IDENTITY + MEASUREMENT) != key + repeat:
                        raise ValueError(f"Unmatched rows for {sweep} {mode} {key} {repeat}")
                    if tuple(row[field] for field in INPUT) != tuple(first[field] for field in INPUT):
                        raise ValueError(f"Different input geometry for {sweep} {mode} {key} {repeat}")
                    data = measure(row, expected, sweep)
                    totals = per_mode.setdefault(mode, Counter())
                    totals["rows"] += 1
                    for check in CHECKS:
                        totals[check + "_fail_rows"] += 1 - data[check + "_ok"]
                    passed = data["status"] == "PASS"
                    if not passed:
                        totals["failed_rows"] += 1
                        groups[mode, sweep, key]["failed_rows"] += 1
                    if not data["area_ok"]:
                        groups[mode, sweep, key]["area_fail_rows"] += 1
                    if not math.isfinite(data["weight_sum_mm2"]):
                        totals["nonfinite_weight_sum_rows"] += 1
                    for kind in ("cell_area_mm2", "relative_cell_area_mm2", "weight_sum_mm2"):
                        if math.isfinite(data[kind]):
                            name = f"max_abs_{kind}_error"
                            totals[name] = max(totals[name], abs(data[kind] - expected[1]))
                    if not data["belonging_ok"] and mode == modes[-1]:
                        print("Invalid patched belonging:", key, repeat, data["vertex_codes"])
                    output_row.update({f"{mode}_{field}": value for field, value in data.items()})
                if writer is None:
                    writer = csv.DictWriter(result, list(output_row))
                    writer.writeheader()
                writer.writerow(output_row)
            required = {(belong, str(order)) for belong in ("0", "1") for order in ORDERS}
            if any(repeats != required for repeats in measurements.values()):
                raise ValueError(f"Expected six measurements per geometry in the {sweep} sweep")
            summary[sweep] = {"geometry_configurations": len(references), "implementations": {}}
            for mode, counts in per_mode.items():
                counts["failed_geometry_configurations"] = sum(
                    bool(groups[mode, sweep, key]["failed_rows"]) for key in references)
                counts["area_failed_geometry_configurations"] = sum(
                    bool(groups[mode, sweep, key]["area_fail_rows"]) for key in references)
                summary[sweep]["implementations"][mode] = dict(counts)
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="directory with MODE-archived.csv and MODE-extended.csv")
    parser.add_argument("comparison", type=Path)
    parser.add_argument("summary", type=Path)
    parser.add_argument("modes", nargs="+")
    args = parser.parse_args()
    summary = compare(args.directory, args.comparison, args.modes)
    args.summary.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))
    raise SystemExit(any(s["implementations"][args.modes[-1]].get("failed_rows", 0) for s in summary.values()))
