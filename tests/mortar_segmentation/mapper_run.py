"""Run the pinned mapper for the coordinate field and for a constant control."""
import json
from pathlib import Path

import KratosMultiphysics as KM
from test_mortar_mapper import TestMortarMapperCore


class Capture(TestMortarMapperCore):
    def _mapper_tests(self, filename, n, m, implicit, inverted, discontinuous,
                      origin_conditions, destination_conditions, tessellation, *unused):
        if tessellation:
            return

        self._TestMortarMapperCore__base_test_mapping(
            filename, n, m, implicit, inverted, discontinuous,
            origin_conditions, destination_conditions, tessellation)
        self.mortar_mapping_double.Execute()
        self.mortar_mapping_vector.Execute()
        node = self.model_part_slave.GetNode(744)
        reference = json.loads(Path(filename + ".json").read_text())["NODE_744"]
        neighbors = {n.Id for condition in self.model_part_slave.Conditions
                     if any(n.Id == 744 for n in condition.GetGeometry())
                     for n in condition.GetGeometry()}

        def values():
            return {i: list(self.model_part_slave.GetNode(i).GetSolutionStepValue(KM.DISPLACEMENT))
                    for i in sorted(neighbors)}

        final = values()
        result = {
            "neighbors": final, "mapped": final[744],
            "temperature": node.GetSolutionStepValue(KM.TEMPERATURE),
            "stored_reference": reference,
            "nodal_area": node.GetValue(KM.NODAL_AREA),
        }
        # The original explicit update stops on its global residual criterion.
        # Find its penultimate iterate by shortening only the iteration cap.
        previous = {i: [0.0]*3 for i in neighbors}
        for cap in range(1, 11):
            parameters = KM.Parameters(json.dumps({
                "echo_level": 0, "consider_tessellation": False,
                "absolute_convergence_tolerance": 1e-9, "relative_convergence_tolerance": 1e-4,
                "max_number_iterations": cap, "integration_order": 2, "origin_variable": "DISPLACEMENT",
                "discontinuous_interface": False, "origin_are_conditions": False,
                "destination_are_conditions": True,
            }))
            mapper = KM.SimpleMortarMapperProcess(
                self.model_part_master, self.model_part_slave, parameters, None)
            mapper.Execute()
            current = values()
            error = max(abs(a-b) for i in neighbors for a, b in zip(final[i], current[i]))
            if error < 1e-11:
                result["actual_iterations"] = cap
                result["previous_iterate"] = previous
                break
            previous = current
        else:
            raise RuntimeError("Iteration-capped mapper did not reproduce the pinned test")
        for source in self.model_part_master.Nodes:
            source.SetSolutionStepValue(KM.DISPLACEMENT, KM.Array3([1.0, -2.0, 3.0]))
        self.mortar_mapping_vector.Execute()
        result["constant"] = list(node.GetSolutionStepValue(KM.DISPLACEMENT))
        print("MAPPER_RESULT " + json.dumps(result), flush=True)


def coplanar_affine_control():
    """The same affine field lies in both interpolation spaces on coincident planes."""
    model = KM.Model()
    root = model.CreateModelPart("Affine")
    root.AddNodalSolutionStepVariable(KM.NORMAL)
    root.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
    origin = root.CreateSubModelPart("Origin")
    destination = root.CreateSubModelPart("Destination")
    props = root.CreateNewProperties(1)

    def field(node):
        x, y = node.X, node.Y
        return [1.0 + 2.0*x - y, -2.0 + x + 3.0*y, 4.0 - x + y]

    for i, (x, y) in enumerate(((-2, -2), (4, -2), (-2, 4)), 1):
        node = origin.CreateNewNode(i, x, y, 0)
        node.SetSolutionStepValue(KM.DISPLACEMENT, KM.Array3(field(node)))
    for i, (x, y) in enumerate(((0, 0), (0, 0.5), (0.5, 0.5), (0.5, 0)), 4):
        destination.CreateNewNode(i, x, y, 0)
    origin.CreateNewElement("Element3D3N", 1, [1, 2, 3], props)
    destination.CreateNewCondition("SurfaceCondition3D4N", 1, [4, 5, 6, 7], props)
    parameters = KM.Parameters('{"origin_variable": "DISPLACEMENT", "origin_are_conditions": false, "integration_order": 2}')
    KM.SimpleMortarMapperProcess(origin, destination, parameters, None).Execute()
    maximum_error = max(abs(a-b) for node in destination.Nodes
                        for a, b in zip(field(node), node.GetSolutionStepValue(KM.DISPLACEMENT)))
    assert maximum_error < 1e-10, maximum_error
    print("MAPPER_AFFINE " + json.dumps({"max_abs_error": maximum_error}))


if __name__ == "__main__":
    Capture().test_mortar_mapping_quad_tri()
    coplanar_affine_control()
