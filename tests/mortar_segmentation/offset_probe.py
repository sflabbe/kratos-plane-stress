"""Inspect how the rotation reference affects the G03 clipping determinant."""
import argparse
from collections import Counter
import csv
import json
import math
from pathlib import Path
import sys


def subtract(a, b):
    return tuple(x-y for x, y in zip(a, b))


def determinant(a, b):
    return a[0]*b[1] - a[1]*b[0]


def parameters(slave, master):
    # G03 bottom edges in the original cyclic ordering.
    a, b = slave[3], slave[0]
    c, d = master[0], master[1]
    u, v, w = subtract(b, a), subtract(d, c), subtract(a, c)
    det = determinant(u, v)
    return {
        "determinant_mm2": det,
        "roundoff_bound_mm2": 8*math.ulp(1.0)*math.hypot(*u)*math.hypot(*v),
        "segment_parameters": [determinant(u, w)/det, determinant(v, w)/det] if det else None,
    }


def stages(slave, master):
    data = {"input": parameters(slave, master)}
    # Projection onto the plane changes only Z for these horizontal interfaces.
    # Work in XY to expose the effect of RotatePoint's final addition.
    for title, origin in (("global", (0.0, 0.0)), ("relative", slave[0])):
        s = [subtract(p, origin) for p in slave]
        m = [subtract(p, origin) for p in master]
        center = tuple(sum(axis)/4 for axis in zip(*s))
        diagonal = subtract(s[2], s[0])
        length = math.hypot(*diagonal)
        xi = tuple(v/length for v in diagonal)
        eta = (xi[1], -xi[0])

        def rotate(p):
            x, y = subtract(p, center)
            return (xi[0]*x + xi[1]*y, eta[0]*x + eta[1]*y)

        sr, mr = ([rotate(p) for p in points] for points in (s, m))
        data[title + "_rotate"] = parameters(sr, mr)
        data[title + "_add_center"] = parameters(
            [tuple(x+c for x, c in zip(p, center)) for p in sr],
            [tuple(x+c for x, c in zip(p, center)) for p in mr])
    return data


def main(raw, output):
    results = {}
    with raw.open(newline="") as stream:
        for row in csv.DictReader(stream):
            if (row["fixture"], row["t_belong"], row["order"], row["slave_shift"], row["master_shift"]) != (
                    "G03", "0", "2", "0", "0"):
                continue
            if row["frame"] not in ("0", "6"):
                continue
            slave, master = ([[x, y] for x, y, _ in json.loads(row[field])]
                             for field in ("slave_xyz", "master_xyz"))
            area = (max(x for x, _ in master) - min(x for x, _ in slave)) * (
                max(y for _, y in master) - min(y for _, y in master))
            results[row["offset"]] = {"represented_mm2": area, **stages(slave, master)}

    # For this skinny cell the side lengths round to 1, 0.5 and 0.5.
    # Its positive area survives evaluation by a cross product.
    a, b, c = (1, 1), (0, 1-2**-31), (0.5, 1)
    sides = (math.dist(a, b), math.dist(b, c), math.dist(c, a))
    half_perimeter = 0.5*sum(sides)
    results["heron_probe"] = {
        "side_lengths": sides,
        "direct_area": abs(determinant(subtract(b, a), subtract(c, a)))/2,
        "heron_area": math.sqrt(half_perimeter*math.prod(half_perimeter-side for side in sides)),
    }
    output.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")


def wheel_offsets(raw, output):
    import KratosMultiphysics as KM

    from tests.test_stock_shell_contact import measure_geometry

    groups = {}
    with raw.open(newline="") as stream:
        for row in csv.DictReader(stream):
            if row["fixture"] not in ("G01", "G02", "G03") or (row["t_belong"], row["order"]) != ("0", "2"):
                continue
            key = ",".join(row[field] for field in ("fixture", "offset", "frame"))
            expected = float(row["analytical_mm2"])
            faces = [(json.loads(row[side + "_xyz"]), json.loads(row[side + "_normal"]))
                     for side in ("slave", "master")]
            measured = measure_geometry(faces)
            counts = groups.setdefault(key, Counter())
            counts["geometry_configurations"] += 1
            counts["area_failures"] += not all(abs(measured[field] - expected) <= 1e-8
                                               for field in ("cell_area_mm2", "weight_sum_mm2"))
            counts["nonpositive_or_nonfinite_weights"] += not measured["weights_mm2"] or any(
                not math.isfinite(w) or w <= 0 for w in measured["weights_mm2"])
    data = {"wheel": str(KM.KratosGlobals.Kernel.Version()), "python": sys.version, "order": 2,
            "t_belong": False, "key": "fixture,offset,frame", "groups": groups}
    output.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--wheel", action="store_true", help="use the installed wheel's Python interface")
    args = parser.parse_args()
    (wheel_offsets if args.wheel else main)(args.raw, args.output)
