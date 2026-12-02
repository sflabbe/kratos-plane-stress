"""Reproduce the stock analysis lifecycle after a native Newton rejection."""
from math import hypot
from pathlib import Path
import sys

import KratosMultiphysics as KM
import KratosMultiphysics.ConstitutiveLawsApplication
import KratosMultiphysics.ShellContactApplication
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

import taskc01b_native as native
from scripts.taskc01b.campaign import json_file


class RejectionObservation(StructuralMechanicsAnalysis):
    def __init__(self):
        project = KM.Parameters(Path("ProjectParameters.json").read_text())
        settings = project["solver_settings"]
        settings["max_iteration"].SetInt(1)
        settings["residual_absolute_tolerance"].SetDouble(1e-16)
        settings["residual_relative_tolerance"].SetDouble(1e-16)
        super().__init__(KM.Model(), project)
        self.criteria = native.Criteria(1e-16, 1e-16)
        self.criteria.SetEchoLevel(settings["echo_level"].GetInt())
        self.skyline = native.Skyline()
        solver = self._GetSolver()
        solver._CreateConvergenceCriterion = lambda: self.criteria
        solver._CreateLinearSolver = lambda: self.skyline
        self.observed = []

    def SolveSolutionStep(self):
        start = self.skyline.calls
        ok = super().SolveSolutionStep()
        info = self.model["Structure"].ProcessInfo
        last = self.criteria.iterations[-1]
        dofs = self._GetSolver()._GetBuilderAndSolver().GetDofSet()
        self.observed.append(dict(step=info[KM.STEP], native_solve_flag=bool(ok),
            free_dofs=sum(not dof.IsFixed() for dof in dofs), iterations=info[KM.NL_ITERATION_NUMBER],
            residual_translation_l2_N=last.residual_force, residual_rotation_l2_Nmm=last.residual_moment,
            residual_solver_l2=hypot(last.residual_force, last.residual_moment),
            linear_solver_calls=self.skyline.calls-start, finalized=False))
        return ok

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        self.observed[-1]["finalized"] = True


if __name__ == "__main__":
    analysis = RejectionObservation()
    try:
        analysis.Run()
    finally:
        json_file(Path(sys.argv[1]), analysis.observed)
    if not any(not row["native_solve_flag"] and row["finalized"] for row in analysis.observed):
        raise SystemExit("The native run did not reproduce finalization after Newton rejection")
