"""Record Task 03a diagnostics around the unchanged staged contact launchers."""
import json
import math
from pathlib import Path
import runpy

import KratosMultiphysics as KM
from KratosMultiphysics.StructuralMechanicsApplication import structural_mechanics_analysis

from tests.mortar_segmentation.compare import projected_polygon
from tests.test_stock_shell_contact import overlap_area, utility


def emit(phase, **data):
    print("BASELINE_OBSERVATION " + json.dumps(dict(phase=phase, **data)), flush=True)


def raw_segmentation(slave, master):
    model = KM.Model()
    part = model.CreateModelPart("PhysicalFaces")
    prop = part.CreateNewProperties(1)
    conditions = []
    for side, (vertices, normal_z) in enumerate(((slave, -1), (master, 1))):
        ids = []
        for i, vertex in enumerate(vertices, 1 + side*4):
            part.CreateNewNode(i, *vertex)
            ids.append(i)
        condition = part.CreateNewCondition(f"SurfaceCondition3D{len(ids)}N", side + 1, ids, prop)
        condition.SetValue(KM.NORMAL, KM.Array3([0, 0, normal_z]))
        conditions.append(condition)
    integrator = utility(len(slave), len(master), order=4)
    quadrature = KM.Matrix()
    intersects = integrator.TestGetExactIntegration(*conditions, quadrature)
    samples = []
    for i in range(quadrature.Size1()):
        local = KM.Array3([quadrature[i, 0], quadrature[i, 1], 0])
        global_point = conditions[0].GetGeometry().GlobalCoordinates(local)
        samples.append([global_point[0], global_point[1], quadrature[i, 2]])
    return {
        "intersects": intersects,
        "reference_mm2": overlap_area(projected_polygon(json.dumps(slave), "0"),
                                      projected_polygon(json.dumps(master), "0")),
        "cell_area_mm2": integrator.TestGetExactAreaIntegration(*conditions),
        "weight_sum_mm2": math.fsum(sample[2] for sample in samples),
        "samples_xy_weight": samples,
    }


def face(element, sign):
    offset = sign * element.Properties[KM.THICKNESS] / 2
    return [(n.X0, n.Y0, n.Z0 + offset) for n in element.GetGeometry()]


def vertical_displacement(nodes, x, y):
    origin, first, last = nodes[0], nodes[1], nodes[-1]
    ax, ay = first.X0-origin.X0, first.Y0-origin.Y0
    bx, by = last.X0-origin.X0, last.Y0-origin.Y0
    dx, dy = x-origin.X0, y-origin.Y0
    det = ax*by - ay*bx
    u, v = (dx*by-dy*bx)/det, (ax*dy-ay*dx)/det
    shape = ((1-u-v, u, v) if len(nodes) == 3 else
             ((1-u)*(1-v), u*(1-v), u*v, (1-u)*v))
    return math.fsum(n.GetSolutionStepValue(KM.DISPLACEMENT_Z)*w for n, w in zip(nodes, shape))


def sum_vector(nodes, variable):
    return [math.fsum(n.GetSolutionStepValue(variable)[i] for n in nodes) for i in range(3)]


class ObservationAnalysis(structural_mechanics_analysis.StructuralMechanicsAnalysis):
    def _InitializeInternals(self):
        part = self.model["Structure"]
        processes = self.project_parameters["processes"]["auxiliar_process_list"]
        settings = next(process["Parameters"] for process in processes.values()
                        if process["python_module"].GetString() == "assign_fixed_shell_contact_pairs_process")
        first_id = settings["first_condition_id"].GetInt()
        pairs = settings["pairs"]
        self.observed_pairs = []
        for i in range(pairs.size()):
            slave, master = (part.GetElement(pairs[i][j].GetInt()) for j in range(2))
            slave_face, master_face = face(slave, -1), face(master, 1)
            condition = part.GetCondition(first_id + i)
            raw = raw_segmentation(slave_face, master_face)
            gap = slave_face[0][2] - master_face[0][2]
            self.observed_pairs.append((condition, list(slave.GetGeometry()),
                                        list(master.GetGeometry()), gap, raw))
            emit("raw_pair", id=condition.Id, slave_element=slave.Id, master_element=master.Id,
                 slave_face=slave_face, master_face=master_face, reference_gap_mm=gap,
                 condition_dof_count=len(condition.GetDofList(part.ProcessInfo)), **raw)
        super()._InitializeInternals()

    def SolveSolutionStep(self):
        converged = super().SolveSolutionStep()
        part = self.model["Structure"]
        info = part.ProcessInfo
        assembled = self._GetSolver()._GetBuilderAndSolver()
        all_dofs = assembled.GetDofSet()
        pairs = []
        for condition, slave, master, gap, raw in self.observed_pairs:
            rhs = KM.Vector()
            condition.CalculateRightHandSide(rhs, info)
            split = 6*len(slave)
            gaps = [gap + vertical_displacement(slave, x, y) - vertical_displacement(master, x, y)
                    for x, y, _ in raw["samples_xy_weight"]]
            # A disjoint uniform patch has a plane gap even with no integration points.
            if not gaps:
                gaps = [gap + s.GetSolutionStepValue(KM.DISPLACEMENT_Z)
                        - m.GetSolutionStepValue(KM.DISPLACEMENT_Z) for s in slave for m in master]
            pairs.append({
                "id": condition.Id, "reference_overlap_mm2": condition.ReferenceOverlapArea(),
                "physical_gap_range_mm": [min(gaps), max(gaps)],
                "condition_equation_ids": condition.EquationIdVector(info),
                "slave_contact_force_N": [math.fsum(rhs[j] for j in range(i, split, 6)) for i in range(3)],
                "master_contact_force_N": [math.fsum(rhs[j] for j in range(split+i, len(rhs), 6))
                                           for i in range(3)],
            })
        nodes = {
            side: list(part.GetSubModelPart(side.capitalize()).Nodes) for side in ("master", "slave")
        }
        emit("step", step=info[KM.STEP], time=info[KM.TIME], converged=bool(converged),
             iterations=info[KM.NL_ITERATION_NUMBER], global_equation_count=assembled.GetEquationSystemSize(),
             free_dof_count=sum(not dof.IsFixed() for dof in all_dofs),
             reaction_N={side: sum_vector(value, KM.REACTION) for side, value in nodes.items()},
             reaction_moment_Nmm={side: sum_vector(value, KM.REACTION_MOMENT) for side, value in nodes.items()},
             free_z_displacements_mm={str(n.Id): n.GetSolutionStepValue(KM.DISPLACEMENT_Z)
                                      for n in part.Nodes if not n.IsFixed(KM.DISPLACEMENT_Z)},
             pairs=pairs)
        return converged


if __name__ == "__main__":
    structural_mechanics_analysis.StructuralMechanicsAnalysis = ObservationAnalysis
    runpy.run_path(str(Path("MainKratos.py")), run_name="__main__")
