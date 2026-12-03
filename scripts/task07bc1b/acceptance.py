"""Guarded static step acceptance for the experimental linear MITC4."""

import argparse
import math
from pathlib import Path
import sys

import KratosMultiphysics as KM

from scripts.taskc02.fail_fast import StructuralMechanicsAnalysis, UnacceptedStep
from scripts.taskc02.fail_fast import AcceptanceGuard


def variables():
    return tuple(KM.KratosGlobals.GetVariable(name) for name in
                 ("MITC4_EAS_REFERENCE_RESULTANT", "MITC4_EAS_ACCEPTANCE"))


def experimental_elements(part):
    activation, _ = variables()
    return [element for element in part.Elements if element.Properties.Has(activation)]


def reject(part):
    _, diagnostic = variables()
    for element in experimental_elements(part):
        element.SetValuesOnIntegrationPoints(diagnostic, [KM.Vector() for _ in range(4)], 0, part.ProcessInfo)


def validate(part, scheme, builder, criteria, strategy):
    """Rebuild the force at the final target and apply the existing nodal criterion."""
    info = part.ProcessInfo
    _, diagnostic = variables()
    elements = [element for element in experimental_elements(part)
                if not element.IsDefined(KM.ACTIVE) or element.Is(KM.ACTIVE)]
    if part.IsDistributed() or part.NumberOfMasterSlaveConstraints():
        raise UnacceptedStep("Local EAS supports serial static steps with direct DOF constraints")
    if not elements:
        raise UnacceptedStep("The guarded analysis requires an active local EAS element")
    rhs = KM.Vector(builder.GetEquationSystemSize(), 0.0)
    builder.BuildRHS(scheme, part, rhs)
    dofs = builder.GetDofSet()
    free = [rhs[dof.EquationId] for dof in dofs if not dof.IsFixed()]
    nodal_norm = math.hypot(*free)
    if free and (not math.isfinite(nodal_norm) or not criteria.PostCriteria(
            part, dofs, strategy.GetSystemMatrix(), strategy.GetSolutionVector(), rhs)):
        raise UnacceptedStep(f"step={info[KM.STEP]} final free-DOF residual={nodal_norm:.17g}")
    accepted = {}
    for element in elements:
        # A nonempty diagnostic shows the RHS build evaluated the current target.
        # With no free equations, authorization can also obtain a skipped trial.
        if free and not element.CalculateOnIntegrationPoints(diagnostic, info):
            raise UnacceptedStep(f"element={element.Id} missing final RHS evaluation")
        status = list(element.Calculate(diagnostic, info))
        if (len(status) != 43 or not all(math.isfinite(value) for value in status)
                or not (0.0 <= status[3] <= 1.0) or status[7] != 5.0 or status[9] != 1.0):
            raise UnacceptedStep(f"element={element.Id} invalid local EAS acceptance data {status}")
        accepted[element.Id] = status
    return {"free_dof_count": len(free), "free_residual_norm": nodal_norm, "elements": accepted}


class GuardedEASAnalysis(AcceptanceGuard, StructuralMechanicsAnalysis):
    """Launch a static analysis with an explicitly configured residual criterion."""

    def InitializeSolutionStep(self):
        try:
            super().InitializeSolutionStep()
        except RuntimeError as error:
            part = self.GetComputingModelPart()
            reject(part)
            raise UnacceptedStep(f"step={part.ProcessInfo[KM.STEP]} {error}") from error

    def SolveSolutionStep(self):
        solver = self._GetSolver()
        part = self.GetComputingModelPart()
        try:
            if (solver.settings["analysis_type"].GetString() != "non_linear" or
                    solver.settings["convergence_criterion"].GetString() != "residual_criterion"):
                raise UnacceptedStep("Configure non_linear static analysis with residual_criterion for local EAS")
            result = super().SolveSolutionStep()
            if result is not True:
                reject(part)
                return result
            criteria = solver._GetConvergenceCriterion()
            self.eas_acceptance = validate(part, solver._GetScheme(), solver._GetBuilderAndSolver(),
                                           criteria, solver._GetSolutionStrategy())
        except RuntimeError as error:
            reject(part)
            raise UnacceptedStep(f"step={part.ProcessInfo[KM.STEP]} {error}") from error
        return True


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parameters", type=Path, nargs="?", default=Path("ProjectParameters.json"))
    args = parser.parse_args()
    stage = GuardedEASAnalysis(KM.Model(), KM.Parameters(args.parameters.read_text(encoding="utf-8")))
    try:
        stage.Run()
    except UnacceptedStep as failure:
        print(f"UNACCEPTED_STEP {failure}", file=sys.stderr, flush=True)
        raise SystemExit(2) from None
