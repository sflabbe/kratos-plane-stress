"""Draft Core regression for planar exact mortar segmentation."""
import math

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest


class TestExactMortarSegmentationRegression(KratosUnittest.TestCase):
    def assert_overlap(self, slave, master, area):
        self.assertEqual(len(slave), len(master))
        count = len(slave)
        model = KM.Model()
        part = model.CreateModelPart("Mortar")
        properties = part.CreateNewProperties(1)
        conditions = []
        for side, (polygon, normal) in enumerate(((slave, -1.0), (master, 1.0))):
            ids = []
            for index, (x, y) in enumerate(polygon, start=1 + side*count):
                part.CreateNewNode(index, x, y, 0.0)
                ids.append(index)
            condition = part.CreateNewCondition(f"SurfaceCondition3D{count}N", side + 1, ids, properties)
            condition.SetValue(KM.NORMAL, KM.Array3([0.0, 0.0, normal]))
            conditions.append(condition)

        utility = getattr(KM, f"ExactMortarIntegrationUtility3D{count}N")(2)
        integration_points = KM.Matrix()
        self.assertTrue(utility.TestGetExactIntegration(*conditions, integration_points))
        cell_area = utility.TestGetExactAreaIntegration(*conditions)
        weights = [integration_points[i, 2] for i in range(integration_points.Size1())]
        self.assertAlmostEqual(cell_area, area, delta=1e-8)
        self.assertTrue(all(math.isfinite(weight) and weight > 0.0 for weight in weights), weights)
        self.assertAlmostEqual(math.fsum(weights), area, delta=1e-8)

    def test_triangle_corner_overlap(self):
        # Triangle of base 7.5 mm and height 3.75 mm.
        self.assert_overlap(((12.5, 0), (2.5, 10), (12.5, 10)), ((0, 0), (10, 0), (10, 10)), 14.0625)

    def test_triangle_edge_overlap(self):
        # Triangle of base 5 mm and height 2.5 mm.
        self.assert_overlap(((15, 0), (5, 10), (15, 10)), ((0, 0), (10, 10), (0, 10)), 6.25)

    def test_shifted_quadrilateral_overlap(self):
        # Rectangle of width 9.85 mm and height 10 mm.
        slave = ((0.15, 0), (0.15, 10), (10.15, 10), (10.15, 0))
        master = ((0, 0), (10, 0), (10, 10), (0, 10))
        self.assert_overlap(slave, master, 98.5)

    def test_shifted_quadrilateral_cyclic_quadrature(self):
        slave = ((0.15, 10), (10.15, 10), (10.15, 0), (0.15, 0))
        master = ((10, 10), (0, 10), (0, 0), (10, 0))
        self.assert_overlap(slave, master, 98.5)


if __name__ == "__main__":
    KratosUnittest.main()
