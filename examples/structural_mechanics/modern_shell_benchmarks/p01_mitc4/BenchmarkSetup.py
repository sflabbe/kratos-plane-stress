"""Loading only. Assembly, equilibrium iterations and material commits use Kratos."""
import json
import math
from pathlib import Path

import KratosMultiphysics as KM
import KratosMultiphysics.ConstitutiveLawsApplication
import KratosMultiphysics.ShellConstitutiveLawsApplication
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import (
    StructuralMechanicsAnalysis,
)

DOFS = (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z,
        KM.ROTATION_X, KM.ROTATION_Y, KM.ROTATION_Z)


class BenchmarkAnalysis(StructuralMechanicsAnalysis):
    def __init__(self, directory="."):
        directory = Path(directory).resolve()
        for name in ("ProjectParameters.json", "StructuralMaterials.json", "Mesh.mdpa", "Benchmark.json"):
            if not (directory / name).is_file():
                raise FileNotFoundError(directory / name)
        self.benchmark = json.loads((directory / "Benchmark.json").read_text())
        self.negative_step = None
        self.mesh_nodes = {}
        self.current_force = {}
        self.current_moment = {}
        project = KM.Parameters((directory / "ProjectParameters.json").read_text())
        settings = project["solver_settings"]
        settings["model_import_settings"]["input_filename"].SetString(str(directory / "Mesh"))
        settings["material_import_settings"]["materials_filename"].SetString(
            str(directory / "StructuralMaterials.json"))
        super().__init__(KM.Model(), project)

    def ModifyInitialGeometry(self):
        super().ModifyInitialGeometry()
        b = self.benchmark
        nx, ny = b["mesh"]
        for n in self.model["Structure"].Nodes:
            i = round(n.X0 / b["length"] * nx)
            j = round(n.Y0 / b["width"] * ny)
            self.mesh_nodes[n.Id] = i, j
            case = b["case"]
            if case.startswith("M"):
                fixed = {2, 3, 4, 5}
                if i == 0 or (i == nx and case in ("M01", "M01S")):
                    fixed.add(0)
                if (i, j) == (0, 0):
                    fixed.add(1)
            elif case == "P01":
                fixed = {0, 1, 5}
                if i in (0, nx):
                    fixed.update((2, 3))
                if j in (0, ny):
                    fixed.update((2, 4))
            else:
                fixed = {1, 3, 5}
                if i == 0:
                    fixed.update((0, 2, 4))
                if i == nx and case in ("B01", "B02"):
                    fixed.add(4)
            for index in fixed:
                n.Fix(DOFS[index])

    def ApplyBoundaryConditions(self):
        super().ApplyBoundaryConditions()
        b = self.benchmark
        nx, ny = b["mesh"]
        length, width, h = (b[k] for k in ("length", "width", "thickness"))
        self.part = self.model["Structure"]
        self.step = self.part.ProcessInfo[KM.STEP]
        self.load = b["path"][self.step - 1]
        axial, extension, shear, rotation, moment, pressure = self.load["commands"]
        for node in self.part.Nodes:
            i, j = self.mesh_nodes[node.Id]
            wx = (0.5 if i in (0, nx) else 1.) * length / nx
            wy = (0.5 if j in (0, ny) else 1.) * width / ny
            fx = axial * wy / width if i == nx else 0.
            fy = fz = my = 0.
            if b["case"] == "M01S":
                fx += shear * h * wx * ((j == ny) - (j == 0))
                fy = shear * h * wy * ((i == nx) - (i == 0))
            if b["case"] == "P01" and 0 < i < nx and 0 < j < ny:
                fz = pressure * wx * wy * math.sin(math.pi*i/nx) * math.sin(math.pi*j/ny)
            if i == nx:
                if b["case"] in ("M01", "M01S"):
                    node.SetSolutionStepValue(KM.DISPLACEMENT_X, extension)
                if b["case"] in ("B01", "B02"):
                    node.SetSolutionStepValue(KM.ROTATION_Y, rotation)
                my = moment * wy / width
            self.current_force[node.Id] = (fx, fy, fz)
            self.current_moment[node.Id] = (0., my, 0.)
            self.part.GetCondition(node.Id).SetValue(SMA.POINT_LOAD, KM.Array3([fx, fy, fz]))
            if b["case"] == "CRB":
                self.part.GetCondition(node.Id + self.part.NumberOfNodes()).SetValue(
                    SMA.POINT_MOMENT, KM.Array3([0., my, 0.]))

    def SolveSolutionStep(self):
        if not self.SolveStep():
            self.negative_step = self.step
            raise RuntimeError(f"Fixed step {self.step} rejected at {self.load['commands']}")
        return True

    def SolveStep(self):
        return super().SolveSolutionStep()
