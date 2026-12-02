import KratosMultiphysics as KM
import KratosMultiphysics.ConstitutiveLawsApplication
import KratosMultiphysics.ShellContactApplication
import KratosMultiphysics.ShellConstitutiveLawsApplication
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

if __name__ == "__main__":
    with open("ProjectParameters.json", "r") as parameter_file:
        parameters = KM.Parameters(parameter_file.read())
    StructuralMechanicsAnalysis(KM.Model(), parameters).Run()
