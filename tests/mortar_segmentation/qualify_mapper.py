"""Independently integrate mixed mortar operators and assemble the node 744 row."""
import argparse
from dataclasses import dataclass
from fractions import Fraction
import json
from pathlib import Path

import numpy as np

from tests.mortar_segmentation.compare_fixed import area2, clip_polygon


@dataclass
class Pair:
    ids: tuple
    slave_ids: tuple
    slave: np.ndarray
    master: np.ndarray
    nodal_normals: np.ndarray
    slave_normal: np.ndarray
    master_normal: np.ndarray
    cells: np.ndarray
    core_d: np.ndarray
    core_m: np.ndarray
    core_ae: np.ndarray

    @classmethod
    def from_line(cls, line):
        values = np.fromstring(line, sep=" ")
        slave = values[2:18].reshape(4, 4)
        master = values[18:30].reshape(3, 4)
        end = 49 + 6*int(values[48])
        ops = values[end:].reshape(4, 11)
        return cls(tuple(map(int, values[:2])), tuple(map(int, slave[:, 0])), slave[:, 1:], master[:, 1:],
                   values[30:42].reshape(4, 3), values[42:45], values[45:48], values[49:end].reshape(-1, 3, 2),
                   ops[:, :4], ops[:, 4:7], ops[:, 7:])


def load(path):
    records = {}
    mapped = None
    for line in path.read_text().splitlines():
        if line.startswith("MORTAR_PAIR "):
            pair = Pair.from_line(line.removeprefix("MORTAR_PAIR "))
            previous = records.setdefault(pair.ids, pair)
            np.testing.assert_array_equal(pair.cells, previous.cells)
        elif line.startswith("MAPPER_RESULT "):
            mapped = json.loads(line.removeprefix("MAPPER_RESULT "))
    if not records or mapped is None:
        raise ValueError(f"No recorded mapper results in {path}")
    return records, mapped


def quad_shapes(x):
    sx = np.array([-1, 1, 1, -1])
    sy = np.array([-1, -1, 1, 1])
    u = 1 + x[:, :1]*sx
    v = 1 + x[:, 1:]*sy
    return u*v/4, np.stack((v*sx, u*sy), axis=1)/4


def inverse_quad(x, nodes):
    local = np.zeros((len(x), 2))
    for _ in range(60):
        n, g = quad_shapes(local)
        j = g @ nodes
        residual = x - n @ nodes
        jt = j.transpose(0, 2, 1)
        update = np.linalg.solve(j @ jt, (j @ residual[..., None]))[..., 0]
        local += update
        if np.max(np.linalg.norm(update, axis=1)) < 1e-13:
            return quad_shapes(local)
    raise ValueError("Independent QUAD4 inverse failed to converge")


def triangle_rule(order):
    if order == 2:
        return np.array([[1/6, 1/6], [2/3, 1/6], [1/6, 2/3]]), np.full(3, 1/6)
    points, weights = np.polynomial.legendre.leggauss(order)
    r, s = np.meshgrid((points+1)/2, (points+1)/2, indexing="ij")
    return np.column_stack((r.flat, ((1-r)*s).flat)), (np.outer(weights, weights)*(1-r)/4).ravel()


def cell_samples(cells, rule, curved=None):
    points, weights = rule
    e1, e2 = (cells[:, i] - cells[:, 0] for i in (1, 2))
    x = (cells[:, 0, None] + points[:, :1]*e1[:, None] + points[:, 1:]*e2[:, None]).reshape(-1, cells.shape[-1])
    if curved is None:
        jac = np.linalg.norm(np.cross(e1, e2), axis=-1)
        return x, (jac[:, None]*weights).ravel()
    jac = np.abs(e1[:, 0]*e2[:, 1] - e1[:, 1]*e2[:, 0])
    _, gradients = inverse_quad(x, curved)
    return x, (jac[:, None]*weights).ravel() / np.abs(np.linalg.det(gradients @ curved))


def reference_cells(pair):
    xi = pair.slave[2] - pair.slave[0]
    xi /= np.linalg.norm(xi)
    eta = np.cross(pair.slave_normal, xi)
    basis = np.stack((xi, eta), axis=1)

    def project(vertices):
        relative = vertices - pair.slave[0]
        relative -= (relative @ pair.slave_normal)[:, None]*pair.slave_normal
        return relative @ basis

    slave, master = project(pair.slave), project(pair.master)
    polygon = clip_polygon([tuple(map(Fraction, p)) for p in slave],
                           [tuple(map(Fraction, p)) for p in master])
    area = float(abs(area2(polygon))/2)
    if area == 0:
        return slave, np.empty((0, 3, 2)), area
    cells = np.array([[polygon[0], a, b] for a, b in zip(polygon[1:], polygon[2:])], dtype=float)
    return slave, cells, area


def integrate(pair, order, true_surface=False):
    # Shift physical coordinates before evaluating the inverse and line projection.
    slave, master = pair.slave - pair.slave[0], pair.master - pair.slave[0]
    if true_surface:
        projected, cells, _ = reference_cells(pair)
        gp, weight = cell_samples(cells, triangle_rule(order), projected)
        n, gradient = inverse_quad(gp, projected)
        j = gradient @ slave
        weight *= np.linalg.norm(np.cross(j[:, 0], j[:, 1]), axis=-1)
        gp = n @ slave
    else:
        cells = quad_shapes(pair.cells.reshape(-1, 2))[0] @ slave
        gp, weight = cell_samples(cells.reshape(-1, 3, 3), triangle_rule(order))
        n, _ = inverse_quad(gp, slave)
    direction = n @ pair.nodal_normals
    normal = pair.master_normal
    gp_master = gp + ((master[0]-gp) @ normal / (direction @ normal))[:, None]*direction
    basis = (master[1:] - master[0]).T
    uv = np.linalg.lstsq(basis, (gp_master-master[0]).T, rcond=None)[0].T
    nm = np.column_stack((1-uv.sum(axis=1), uv))
    g = (n.T * weight) @ n
    diagonal = n.T @ weight
    try:
        ginv = np.linalg.inv(g)
        condition = np.linalg.norm(g)*np.linalg.norm(ginv)
    except np.linalg.LinAlgError:
        condition = np.inf
    ae = (diagonal[:, None]*ginv) if condition <= 1e-4/np.finfo(float).eps else np.eye(4)
    d = ae @ g
    m = ae @ ((n.T * weight) @ nm)
    return d, m, ae, float(sum(weight))


def assembled(records, mapped, order=None, true_surface=False):
    rows = {}
    for pair in records.values():
        idx = pair.slave_ids.index(744)
        if order:
            d, m, ae, area = integrate(pair, order, true_surface)
        else:
            d, m, ae = pair.core_d, pair.core_m, pair.core_ae
            area = float(d.sum())
        rhs = m[idx] @ pair.master
        neighbor_values = np.array([mapped["neighbors"][str(i)] for i in pair.slave_ids])
        neighbor_values[idx, :] = 0.0
        previous = np.array([mapped["previous_iterate"][str(i)] for i in pair.slave_ids])
        rows[pair.ids] = {
            "D_row": d[idx].tolist(), "M_row": m[idx].tolist(), "D_diagonal": float(d[idx, idx]),
            "rhs": rhs.tolist(), "offdiagonal": (d[idx] @ neighbor_values).tolist(),
            "previous_du": (d[idx] @ previous).tolist(),
            "partition_error": float(np.max(np.abs(d.sum(axis=1)-m.sum(axis=1)))),
            "identity_fallback": bool(np.array_equal(ae, np.eye(4))), "area": area,
            "projected_reference": reference_cells(pair)[2],
            "operator_error": max(float(np.max(np.abs(d-pair.core_d))), float(np.max(np.abs(m-pair.core_m)))),
        }
    diagonal = sum(row["D_diagonal"] for row in rows.values())
    rhs = np.sum([row["rhs"] for row in rows.values()], axis=0)
    offdiag = np.sum([row["offdiagonal"] for row in rows.values()], axis=0)
    previous_du = np.sum([row["previous_du"] for row in rows.values()], axis=0)
    explicit_update = np.array(mapped["previous_iterate"]["744"]) + (rhs-previous_du)/diagonal
    return {"node_744": ((rhs-offdiag)/diagonal).tolist(), "normalization": diagonal,
            "last_explicit_update": explicit_update.tolist(),
            "rhs": rhs.tolist(), "offdiagonal": offdiag.tolist(),
            "max_partition_error": max(row["partition_error"] for row in rows.values()),
            "max_operator_error": max(row["operator_error"] for row in rows.values()),
            "pairs": {f"{i}/{j}": row for (i, j), row in rows.items()}}


def main(directory, modes=("stock", "A", "AB")):
    results = {}
    for mode in modes:
        records, mapped = load(directory / f"{mode}-mapper.log")
        built = assembled(records, mapped)
        recomputed = assembled(records, mapped, 2)
        refined = assembled(records, mapped, 12)
        np.testing.assert_allclose(recomputed["last_explicit_update"], mapped["mapped"], rtol=0, atol=1e-9)
        np.testing.assert_allclose(recomputed["normalization"], mapped["nodal_area"], rtol=0, atol=1e-9)
        assert recomputed["max_partition_error"] < 1e-11
        np.testing.assert_allclose(mapped["constant"], [1, -2, 3], rtol=0, atol=2e-5)
        entry = {"measured": mapped, "captured_operators": built, "independent_order_2": recomputed,
                 "refined_same_cells": refined}
        if mode in ("AB", "AB2"):
            entry["independent_curved_domain"] = assembled(records, mapped, 12, True)
            entry["curved_domain_convergence"] = assembled(records, mapped, 8, True)["node_744"]
        results[mode] = entry
    (directory / "mapper_qualification.json").write_text(json.dumps(results, indent=2) + "\n")
    for mode, value in results.items():
        print(mode, [(name, d.get("node_744", d.get("mapped")) if isinstance(d, dict) else d)
                     for name, d in value.items()])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--modes", nargs="+", default=("stock", "A", "AB"))
    args = parser.parse_args()
    main(args.directory, args.modes)
