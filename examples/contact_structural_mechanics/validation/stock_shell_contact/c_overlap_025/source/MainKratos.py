from pathlib import Path

import KratosMultiphysics as KM
import KratosMultiphysics.ConstitutiveLawsApplication
import KratosMultiphysics.ContactStructuralMechanicsApplication
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import (
    StructuralMechanicsAnalysis,
)


if __name__ == "__main__":
    parameters = KM.Parameters(Path("ProjectParameters.json").read_text())
    StructuralMechanicsAnalysis(KM.Model(), parameters).Run()
