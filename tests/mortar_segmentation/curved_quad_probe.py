"""Replay captured curved mortar pairs with the selected Core."""
import argparse
from fractions import Fraction
import json
import math
from pathlib import Path

import KratosMultiphysics as KM

from tests.mortar_segmentation.compare_fixed import represented_area


def area(pair):
    model = KM.Model()
    part = model.CreateModelPart("Mortar")
    properties = part.CreateNewProperties(1)
    conditions = []
    node_id = 0
    for side, name in enumerate(("slave", "master")):
        face = pair[name]
        ids = []
        for xyz in face["nodes"]:
            node_id += 1
            part.CreateNewNode(node_id, *xyz)
            ids.append(node_id)
        condition = part.CreateNewCondition(f"SurfaceCondition3D{len(ids)}N", side+1, ids, properties)
        condition.SetValue(KM.NORMAL, KM.Array3(face["normal"]))
        conditions.append(condition)
    slave_count, master_count = (len(pair[side]["nodes"]) for side in ("slave", "master"))
    suffix = f"3D{slave_count}N"
    if slave_count != master_count:
        suffix += f"{master_count}N"
    utility = getattr(KM, "ExactMortarIntegrationUtility" + suffix)(2)
    return utility.TestGetExactAreaIntegration(*conditions)


def projected_reference(pair):
    def subtract(a, b):
        return tuple(x-y for x, y in zip(a, b))

    def dot(a, b):
        return sum(x*y for x, y in zip(a, b))

    slave = pair["slave"]
    normal = slave["normal"]
    origin = slave["nodes"][0]
    diagonal = subtract(slave["nodes"][2], origin)
    length = math.hypot(*diagonal)
    xi = tuple(x/length for x in diagonal)
    eta = tuple(normal[i-2]*xi[i-1]-normal[i-1]*xi[i-2] for i in range(3))

    def project(p):
        relative = subtract(p, origin)
        distance = dot(relative, normal)
        planar = tuple(x-distance*n for x, n in zip(relative, normal))
        return (Fraction(dot(planar, xi)), Fraction(dot(planar, eta)))

    return represented_area([project(p) for p in slave["nodes"]],
                            [project(p) for p in pair["master"]["nodes"]])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pair", type=Path)
    args = parser.parse_args()
    data = json.loads(args.pair.read_text(encoding="utf-8"))
    pairs = data if isinstance(data, list) else [data]
    for pair in pairs:
        print(f"slave {pair['slave_condition_id']}, master "
              f"{pair.get('master_condition_id', pair.get('master_element_id'))}: "
              f"cell area = {area(pair):.17g}, projected reference = {projected_reference(pair):.17g}")
