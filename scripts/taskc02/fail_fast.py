"""Opt-in verification stage that stops on an unaccepted solve."""
from pathlib import Path
import sys

import KratosMultiphysics as KM
import KratosMultiphysics.ConstitutiveLawsApplication
import KratosMultiphysics.ShellConstitutiveLawsApplication
import KratosMultiphysics.ShellContactApplication
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis


class UnacceptedStep(RuntimeError):
    """The live model has been advanced and must be discarded."""


class AcceptanceGuard:
    def RunSolutionLoop(self):
        while self.KeepAdvancingSolutionLoop():
            self.time = self._AdvanceTime()
            self.InitializeSolutionStep()
            result = self.SolveSolutionStep()
            if result is not True:
                info = self.GetComputingModelPart().ProcessInfo
                raise UnacceptedStep(f"step={info[KM.STEP]} time={self.time} solver_result={result!r}")
            self.FinalizeSolutionStep()
            self.OutputSolutionStep()


class FailFastAnalysis(AcceptanceGuard, StructuralMechanicsAnalysis):
    """Use as an alternative launcher for the tested static analysis path."""


def main(path):
    stage = FailFastAnalysis(KM.Model(), KM.Parameters(path.read_text(encoding="utf-8")))
    try:
        stage.Run()
    except UnacceptedStep as failure:
        print(f"UNACCEPTED_STEP {failure}", file=sys.stderr, flush=True)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main(Path("ProjectParameters.json")))
