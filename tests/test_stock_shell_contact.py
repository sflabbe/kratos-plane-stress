"""Stock Kratos shell contact and independent exact-mortar quadrature checks."""

import importlib.util
import json
import math
import os
from pathlib import Path
import shutil
import sys
import tempfile
import unittest


GALLERY = (Path(__file__).resolve().parents[1] /
           "examples/contact_structural_mechanics/validation/stock_shell_contact")
OVERLAPS = (100, 75, 50, 25, 0)
AREA_TOL = 1e-8  # mm^2
REACTION_TOL = 1e-5  # N or N mm
SQUARE = ((0, 0), (10, 0), (10, 10), (0, 10))
TRIANGLE = SQUARE[:3]
HAS_KRATOS = importlib.util.find_spec("KratosMultiphysics") is not None
HAS_CONTACT = HAS_KRATOS and importlib.util.find_spec(
    "KratosMultiphysics.ContactStructuralMechanicsApplication"
) is not None

if HAS_KRATOS:
    import KratosMultiphysics as KM


def cross(a, b, point):
    return (b[0] - a[0]) * (point[1] - a[1]) - (b[1] - a[1]) * (point[0] - a[0])


def intersection(subject, clip):
    """Clip convex CCW polygons in the reference plane."""
    polygon = list(subject)
    for a, b in zip(clip, clip[1:] + clip[:1]):
        if not polygon:
            return []
        previous = polygon[-1]
        previous_side = cross(a, b, previous)
        clipped = []
        for current in polygon:
            current_side = cross(a, b, current)
            if (previous_side >= 0) != (current_side >= 0):
                fraction = previous_side / (previous_side - current_side)
                clipped.append(tuple(p + fraction * (c - p) for p, c in zip(previous, current)))
            if current_side >= 0:
                clipped.append(current)
            previous, previous_side = current, current_side
        polygon = clipped
    return polygon


def overlap_area(subject, clip):
    polygon = intersection(subject, clip)
    return abs(sum(a[0] * b[1] - a[1] * b[0]
                   for a, b in zip(polygon, polygon[1:] + polygon[:1]))) / 2


def shift(polygon, dx, dy=0):
    return tuple((x + dx, y + dy) for x, y in polygon)


def lift(x, y, z, tilted):
    if tilted:
        # Orthonormal frame with both an in-plane rotation and an out-of-plane tilt.
        return (3 + 0.6*x - 0.48*y + 0.64*z,
                -7 + 0.8*x + 0.36*y - 0.48*z,
                11 + 0.8*y + 0.6*z)
    return x, y, z


def triangulations(percent):
    slave = shift(SQUARE, 10 * (100-percent)/100)
    return ((TRIANGLE, (SQUARE[0], SQUARE[2], SQUARE[3])),
            ((slave[0], slave[1], slave[3]), slave[1:]))


def triangulated_stock_force(percent, penetration, penalty=2.0):
    """Full-active-set nodal penalty reference using exact TRI3 intersection polygons."""
    master, slave = triangulations(percent)
    row_squares = []
    for s in slave:
        edges = ((s[1], s[2]), (s[2], s[0]), (s[0], s[1]))
        for m in master:
            polygon = intersection(s, m)
            row_weights = [0.0] * 3
            for b, c in zip(polygon[1:], polygon[2:]):
                a = polygon[0]
                area = cross(a, b, c) / 2
                centroid = tuple(sum(axis) / 3 for axis in zip(a, b, c))
                for i, (start, end) in enumerate(edges):
                    row_weights[i] += area * cross(start, end, centroid) / cross(*s)
            row_squares.extend(value**2 for value in row_weights)
    return penalty * penetration * math.fsum(row_squares)


def utility(slave_count, master_count, order=2, delaunator=False):
    suffix = f"3D{slave_count}N"
    if master_count != slave_count:
        suffix += f"{master_count}N"
    return getattr(KM, "ExactMortarIntegrationUtility" + suffix)(order, 1e24, 0, 1.0, delaunator)


def weights(integrator, slave, master):
    quadrature = KM.Matrix()
    intersects = integrator.TestGetExactIntegration(slave, master, quadrature)
    return intersects, [quadrature[i, 2] for i in range(quadrature.Size1())]


def measure_geometry(faces, order=2, delaunator=False):
    model = KM.Model()
    part = model.CreateModelPart("Segmentation")
    prop = part.CreateNewProperties(1)
    conditions = []
    for side, (points, normal) in enumerate(faces):
        ids = []
        for index, point in enumerate(points, side * 4 + 1):
            part.CreateNewNode(index, *point)
            ids.append(index)
        condition = part.CreateNewCondition(f"SurfaceCondition3D{len(ids)}N", side + 1, ids, prop)
        condition.SetValue(KM.NORMAL, KM.Array3(list(normal)))
        conditions.append(condition)
    integrator = utility(*(len(points) for points, _ in faces), order=order, delaunator=delaunator)
    intersects, values = weights(integrator, *conditions)
    return {
        "intersects": intersects, "weights_mm2": values, "weight_sum_mm2": math.fsum(values),
        "cell_area_mm2": integrator.TestGetExactAreaIntegration(*conditions),
    }


def integrate_pair(slave, master, exchange, permute, tilted, order, gap):
    faces = [(slave, 0.0, False), (master, gap, True)]
    if exchange:
        faces.reverse()
    geometry = []
    for side, (polygon, z, reverse) in enumerate(faces):
        if reverse:
            polygon = polygon[::-1]
        if permute:
            advance = side + 1
            polygon = polygon[advance:] + polygon[:advance]
        normal = (0.64, -0.48, 0.6) if tilted else (0.0, 0.0, 1.0)
        geometry.append(([lift(x, y, z, tilted) for x, y in polygon],
                         [-n if reverse else n for n in normal]))
    return measure_geometry(geometry, order)


def segmentation_cases():
    cases = {
        "tri_identical": (TRIANGLE, TRIANGLE),
        "quad_identical": (SQUARE, SQUARE),
        "tri_nonmatching": (TRIANGLE, (SQUARE[0], SQUARE[1], SQUARE[3])),
        "tri_partial": (TRIANGLE, shift(TRIANGLE, 2.5, 1.0)),
        "quad_partial": (SQUARE, shift(SQUARE, 2.5, 1.0)),
        "mixed_inside": (TRIANGLE, SQUARE),
        "mixed_partial": (TRIANGLE, shift(SQUARE, 2.5, 1.0)),
        "tri_disjoint": (TRIANGLE, shift(TRIANGLE, 12)),
        "quad_disjoint": (SQUARE, shift(SQUARE, 12)),
        "mixed_disjoint": (TRIANGLE, shift(SQUARE, 12)),
    }
    for name, (slave, master) in cases.items():
        for exchange in (False, True):
            for permute in (False, True):
                for tilted in (False, True):
                    for order in (1, 2):
                        for gap in (0.0, 0.05):
                            yield {
                                "case": name, "exchange": exchange, "permuted": permute,
                                "tilted": tilted, "integration_order": order, "normal_gap_mm": gap,
                                "reference_mm2": overlap_area(slave, master),
                                **integrate_pair(slave, master, exchange, permute, tilted, order, gap),
                            }


def shell_face(slave, master, z=-0.1):
    return (([(x, y, z) for x, y in slave], (0., 0., -1.)),
            ([(x, y, 0.) for x, y in master], (0., 0., 1.)))


def geometry_regressions():
    cases = {
        "tri_zero_area": (((12.5, 0), (2.5, 10), (12.5, 10)), TRIANGLE),
        "tri_half_area": (((15, 0), (5, 10), (15, 10)), (SQUARE[0], SQUARE[2], SQUARE[3])),
        "quad_area_loss": (shift((SQUARE[0], SQUARE[3], SQUARE[2], SQUARE[1]), 0.15), SQUARE),
    }
    for name, (slave, master) in cases.items():
        for order in (1, 2):
            for mode in ("stock_default", "stock_delaunator", "cyclic_slave"):
                points = slave[1:] + slave[:1] if mode == "cyclic_slave" else slave
                yield {
                    "case": name, "mode": mode, "integration_order": order,
                    "reference_mm2": overlap_area(slave, master),
                    **measure_geometry(shell_face(points, master, z=0.0), order,
                                       delaunator=mode == "stock_delaunator"),
                }


def triangulated_areas():
    for percent in OVERLAPS:
        master, slave = triangulations(percent)
        pairs = []
        for s in slave:
            s_cw = (s[0], s[2], s[1])
            for m in master:
                geometry = shell_face(s_cw, m)
                pairs.append({
                    "reference_mm2": overlap_area(s, m),
                    **measure_geometry(geometry),
                    "delaunator": measure_geometry(geometry, delaunator=True),
                })
        yield {
            "percent": percent, "pairs": pairs,
            "reference_mm2": math.fsum(pair["reference_mm2"] for pair in pairs),
            "weight_sum_mm2": math.fsum(pair["weight_sum_mm2"] for pair in pairs),
        }


def run_stock(case):
    import KratosMultiphysics.ConstitutiveLawsApplication
    import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA
    from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import (
        StructuralMechanicsAnalysis,
    )

    observations = []

    class RecordingAnalysis(StructuralMechanicsAnalysis):
        def FinalizeSolutionStep(self):
            part = self.model["Structure"]
            info = part.ProcessInfo
            in_contact = part.GetSubModelPart("ComputingContact")
            pairs = []
            for condition in in_contact.Conditions:
                geom = condition.GetGeometry()
                slave = list(geom.GetGeometryPart(0))
                master = list(geom.GetGeometryPart(1))
                dofs = condition.GetDofList(info)
                lhs, rhs = KM.Matrix(), KM.Vector()
                isolated = condition.IsDefined(KM.ISOLATED), condition.Is(KM.ISOLATED)
                try:
                    condition.CalculateLocalSystem(lhs, rhs, info)
                finally:
                    if isolated[0]:
                        condition.Set(KM.ISOLATED, isolated[1])
                    else:
                        condition.Reset(KM.ISOLATED)
                geometry = [([(n.X, n.Y, n.Z) for n in nodes], (0., 0., normal))
                            for nodes, normal in ((slave, -1.), (master, 1.))]
                tessellation = condition.Properties.Has(CSMA.CONSIDER_TESSELLATION) and (
                    condition.Properties.GetValue(CSMA.CONSIDER_TESSELLATION)
                )
                pairs.append({
                    "id": condition.Id, "active": condition.Is(KM.ACTIVE),
                    "parent_nodes": [node.Id for node in slave],
                    "paired_nodes": [node.Id for node in master],
                    "dof_variables": [dof.GetVariable().Name() for dof in dofs],
                    "equation_ids": condition.EquationIdVector(info),
                    "dof_equation_ids": [dof.EquationId for dof in dofs],
                    "rhs_N": list(rhs), "lhs_shape": [lhs.Size1(), lhs.Size2()],
                    "lhs_max_abs": max(abs(lhs[i, j]) for i in range(lhs.Size1()) for j in range(lhs.Size2())),
                    "consider_tessellation": tessellation,
                    "overlap": measure_geometry(geometry, delaunator=tessellation),
                })
            super().FinalizeSolutionStep()
            observations.append({
                "time": info[KM.TIME], "penalty": info[KM.INITIAL_PENALTY], "pairs": pairs,
                "nodes": [{
                    "id": node.Id, "side": "master" if node.Id <= 4 else "slave",
                    "position_mm": [node.X, node.Y, node.Z],
                    "active": node.Is(KM.ACTIVE), "slip": node.Is(KM.SLIP),
                    "gap_weighted": node.GetSolutionStepValue(CSMA.WEIGHTED_GAP),
                    "reaction_N": list(node.GetSolutionStepValue(KM.REACTION)),
                    "reaction_moment_Nmm": list(node.GetSolutionStepValue(KM.REACTION_MOMENT)),
                } for node in part.Nodes],
            })

    with tempfile.TemporaryDirectory() as tmp:
        source = Path(tmp) / "source"
        shutil.copytree(GALLERY / case / "source", source, ignore=shutil.ignore_patterns("__pycache__"))
        start = Path.cwd()
        try:
            os.chdir(source)
            parameters = KM.Parameters(Path("ProjectParameters.json").read_text())
            analysis = RecordingAnalysis(KM.Model(), parameters)
            analysis.Run()
        finally:
            os.chdir(start)
    return observations


def resultant(step, side, variable):
    return tuple(math.fsum(node[variable][i] for node in step["nodes"] if node["side"] == side)
                 for i in range(3))


def gallery_cases():
    return ("a_physical_gap", "b_physical_friction", "b_midsurface_control",
            *(f"c_overlap_{percent:03d}" for percent in OVERLAPS))


class TestGeometryReference(unittest.TestCase):
    def test_nonmatching_partitions(self):
        for percent in OVERLAPS:
            with self.subTest(percent=percent):
                master, slave = triangulations(percent)
                self.assertAlmostEqual(sum(overlap_area(s, m) for s in slave for m in master),
                                       percent, delta=AREA_TOL)


@unittest.skipUnless(HAS_KRATOS, "Kratos core is required for native quadrature")
class TestExactMortarSegmentation(unittest.TestCase):
    def assert_overlap(self, measurement):
        expected = measurement["reference_mm2"]
        self.assertAlmostEqual(measurement["weight_sum_mm2"], expected, delta=AREA_TOL)
        self.assertAlmostEqual(measurement["cell_area_mm2"], expected, delta=AREA_TOL)
        if expected > AREA_TOL:
            self.assertTrue(measurement["intersects"])

    def test_quadrature_matrix(self):
        for measurement in segmentation_cases():
            with self.subTest(**{k: measurement[k] for k in (
                "case", "exchange", "permuted", "tilted", "integration_order", "normal_gap_mm",
            )}):
                self.assert_overlap(measurement)

    def test_cyclic_and_alternate_triangle_controls(self):
        for measurement in geometry_regressions():
            if measurement["mode"] == "cyclic_slave" or (
                measurement["mode"] == "stock_delaunator"
                and measurement["case"].startswith("tri_")
            ):
                with self.subTest(case=measurement["case"], mode=measurement["mode"],
                                  order=measurement["integration_order"]):
                    self.assert_overlap(measurement)


# The archived stock expectations remain the default. Select the patched
# assertions explicitly; never infer the mode from the measured areas.
MORTAR_VERIFICATION = os.environ.get("KRATOS_MORTAR_VERIFICATION", "stock")
if MORTAR_VERIFICATION not in ("stock", "patched"):
    raise ValueError("KRATOS_MORTAR_VERIFICATION must be stock or patched")
if "KRATOS_MORTAR_VERIFICATION" in os.environ and not HAS_KRATOS:
    raise RuntimeError("Explicit mortar verification requires Kratos Core")


def stock_segmentation_failure(test):
    return unittest.expectedFailure(test) if MORTAR_VERIFICATION == "stock" else test


@unittest.skipUnless(HAS_KRATOS, "Kratos core is required for native quadrature")
class TestKnownSegmentationFailures(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.measurements = {(r["case"], r["mode"], r["integration_order"]): r
                            for r in geometry_regressions()}

    def assert_exact_area(self, case, mode="stock_default"):
        measurement = self.measurements[case, mode, 2]
        self.assertAlmostEqual(measurement["weight_sum_mm2"], measurement["reference_mm2"],
                               delta=AREA_TOL, msg=str(measurement))

    @stock_segmentation_failure
    def test_triangle_entire_overlap_lost(self):
        self.assert_exact_area("tri_zero_area")

    @stock_segmentation_failure
    def test_triangle_half_overlap_lost(self):
        self.assert_exact_area("tri_half_area")

    @stock_segmentation_failure
    def test_quadrilateral_overlap_lost(self):
        self.assert_exact_area("quad_area_loss")

    @stock_segmentation_failure
    def test_quadrilateral_delaunator_excess_area(self):
        self.assert_exact_area("quad_area_loss", mode="stock_delaunator")


@unittest.skipUnless(HAS_CONTACT, "Stock ContactStructuralMechanicsApplication is required")
class TestStockShellContact(unittest.TestCase):
    def assert_translational_contact(self, step, count):
        for pair in step["pairs"]:
            self.assertEqual(pair["dof_variables"], ["DISPLACEMENT_X", "DISPLACEMENT_Y",
                                                     "DISPLACEMENT_Z"] * count)
            self.assertEqual(pair["lhs_shape"], [3*count, 3*count])
            self.assertEqual(len(pair["rhs_N"]), 3*count)
            self.assertEqual(pair["equation_ids"], pair["dof_equation_ids"])
            self.assertEqual(len(set(pair["equation_ids"])), 3*count)
        for node in step["nodes"]:
            for value in node["reaction_moment_Nmm"]:
                self.assertAlmostEqual(value, 0.0, delta=REACTION_TOL)

    def assert_force_balance(self, step):
        for master, slave in zip(resultant(step, "master", "reaction_N"),
                                 resultant(step, "slave", "reaction_N")):
            self.assertAlmostEqual(master + slave, 0.0, delta=REACTION_TOL)

    def test_physical_face_closure(self):
        for case, steps, separation, shift_x in (
            ("a_physical_gap", 4, 2.95, 0.0),
            ("b_physical_friction", 8, 2.90, 0.2),
        ):
            with self.subTest(case=case):
                history = run_stock(case)
                self.assertEqual(len(history), steps)
                for step in history:
                    self.assertEqual(len(step["pairs"]), 1)
                    self.assertEqual(step["penalty"], 2.0)
                    self.assert_translational_contact(step, 8)
                    self.assertEqual(step["pairs"][0]["lhs_max_abs"], 0.0)
                    self.assertTrue(all(value == 0.0 for value in step["pairs"][0]["rhs_N"]))
                    for node in step["nodes"]:
                        self.assertFalse(node["active"])
                        for value in node["reaction_N"]:
                            self.assertAlmostEqual(value, 0.0, delta=REACTION_TOL)
                self.assertAlmostEqual(history[-1]["nodes"][4]["position_mm"][2], separation)
                self.assertAlmostEqual(history[-1]["nodes"][4]["position_mm"][0], shift_x)

    def test_frictional_midsurface_control(self):
        history = run_stock("b_midsurface_control")
        self.assertEqual(len(history), 8)
        compressed, sliding = history[3], history[-1]
        normal_reference = 2.0 * 0.1 * 4 * (100.0/4)**2
        self.assertAlmostEqual(resultant(compressed, "master", "reaction_N")[2],
                               normal_reference, delta=REACTION_TOL)
        for step in (compressed, sliding):
            self.assertEqual(len(step["pairs"]), 1)
            self.assert_translational_contact(step, 8)
            self.assertGreater(step["pairs"][0]["lhs_max_abs"], 0.0)
            self.assert_force_balance(step)
        self.assertTrue(all(node["active"] and node["slip"] for node in sliding["nodes"][4:]))
        self.assertGreater(abs(resultant(sliding, "master", "reaction_N")[0]), REACTION_TOL)

    def test_nonmatching_shell_overlap(self):
        for reference in triangulated_areas():
            percent = reference["percent"]
            with self.subTest(percent=percent):
                history = run_stock(f"c_overlap_{percent:03d}")
                self.assertEqual(len(history), 4)
                step = history[-1]
                self.assertEqual(len(step["pairs"]), 4 if percent else 0)
                self.assert_translational_contact(step, 6)
                self.assert_force_balance(step)
                area = math.fsum(p["overlap"]["weight_sum_mm2"] for p in step["pairs"])
                self.assertAlmostEqual(area, reference["weight_sum_mm2"], delta=AREA_TOL)
                force = resultant(step, "master", "reaction_N")[2]
                self.assertAlmostEqual(history[0]["nodes"][4]["position_mm"][2], -0.0175)
                self.assertAlmostEqual(step["nodes"][4]["position_mm"][2], -0.1)
                if percent in (100, 25, 0):
                    self.assertAlmostEqual(force, triangulated_stock_force(percent, 0.1),
                                           delta=REACTION_TOL)
                else:
                    self.assertGreater(force, 0.0)


def record(path):
    evidence = {
        "segmentation": list(segmentation_cases()), "triangulated_areas": list(triangulated_areas()),
        "geometry_regressions": list(geometry_regressions()),
        "structural": {case: run_stock(case) for case in gallery_cases()},
    }
    Path(path).write_text(json.dumps(evidence, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    if sys.argv[1:2] == ["--record"]:
        record(sys.argv[2])
    else:
        unittest.main()
