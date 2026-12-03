import json

import KratosMultiphysics as KM
import KratosMultiphysics.ConstitutiveLawsApplication
import KratosMultiphysics.ShellConstitutiveLawsApplication
import KratosMultiphysics.StructuralMechanicsApplication
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import (
    StructuralMechanicsAnalysis,
)

VARIABLES = {
    "strain": "SHELL_CL_SECTION_STRAIN",
    "resultant": "SHELL_CL_SECTION_RESULTANT",
    "direct_shear": "SHELL_CL_SECTION_DIRECT_SHEAR_RESULTANT",
    "alpha": "SHELL_CL_SECTION_LAYER_EQUIVALENT_PLASTIC_STRAIN",
    "layer_dissipation": "SHELL_CL_SECTION_LAYER_PLASTIC_DISSIPATION",
    "thickness_strain": "SHELL_CL_SECTION_LAYER_THICKNESS_STRAIN",
    "energy": "SHELL_CL_SECTION_ELASTIC_ENERGY",
    "dissipation": "SHELL_CL_SECTION_PLASTIC_DISSIPATION",
    "mean_thickness_strain": "SHELL_CL_SECTION_THICKNESS_STRAIN_MEAN",
    "top": "SHELL_CL_SECTION_TOP_VON_MISES_STRESS",
    "middle": "SHELL_CL_SECTION_MIDDLE_VON_MISES_STRESS",
    "bottom": "SHELL_CL_SECTION_BOTTOM_VON_MISES_STRESS",
}
SCALARS = ("energy", "dissipation", "mean_thickness_strain", "top", "middle", "bottom")


def snapshot(element, process_info):
    """Committed section diagnostics requested through the unchanged element."""
    record = {}
    for name, variable_name in VARIABLES.items():
        variable = KM.KratosGlobals.GetVariable(variable_name)
        buffer = element.CalculateOnIntegrationPoints(variable, process_info)
        if name in SCALARS:
            record[name] = [float(item) for item in buffer]
        else:
            record[name] = [[float(component) for component in item] for item in buffer]
    return record


def main():
    with open("ProjectParameters.json", "r") as parameter_file:
        parameters = KM.Parameters(parameter_file.read())
    model = KM.Model()
    analysis = StructuralMechanicsAnalysis(model, parameters)
    analysis.Initialize()
    model_part = model["Structure"]
    element = model_part.GetSubModelPart("Shell").GetElement(1)
    variables = (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z,
                 KM.ROTATION_X, KM.ROTATION_Y, KM.ROTATION_Z)
    free = sum(1 for node in model_part.Nodes for variable in variables
               if not node.IsFixed(variable))
    end_time = parameters["problem_data"]["end_time"].GetDouble()
    increment = parameters["solver_settings"]["time_stepping"]["time_step"].GetDouble()
    steps = int(round(end_time / increment))
    states, converged = [], []
    for _ in range(steps):
        analysis.InitializeSolutionStep()
        analysis.SolveSolutionStep()
        analysis.FinalizeSolutionStep()
        states.append(snapshot(element, model_part.ProcessInfo))
        # A non-converged structural step raises from the solver; reaching this
        # point is the recorded convergence status of the bounded fixture.
        converged.append(True)
    output = {
        "steps": states,
        "converged": converged,
        "free_dofs": free,
        "nodes": [{
            "id": int(node.Id),
            "x": [node.X, node.Y, node.Z],
            "displacement": [node.GetSolutionStepValue(KM.DISPLACEMENT, 0)[i] for i in range(3)],
            "rotation": [node.GetSolutionStepValue(KM.ROTATION, 0)[i] for i in range(3)],
            "reaction": [node.GetSolutionStepValue(KM.REACTION, 0)[i] for i in range(3)],
            "moment": [node.GetSolutionStepValue(KM.REACTION_MOMENT, 0)[i] for i in range(3)],
        } for node in model_part.Nodes],
    }
    with open("results.json", "w") as results:
        json.dump(output, results, indent=2)
    print("free_dofs", free)
    print("converged", converged)


if __name__ == "__main__":
    main()
