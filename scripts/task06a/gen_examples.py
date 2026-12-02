#!/usr/bin/env python3
"""Generate the canonical modern-shell validation examples under
examples/structural_mechanics/modern_shell_validation/.

Run from anywhere with a stock Python 3:  python3 scripts/task06a/gen_examples.py
"""
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
BASE = os.path.join(ROOT, "examples", "structural_mechanics", "modern_shell_validation")

TWO_PI = 6.2831853071795864

INNER = {
    "E": {
        "name": "KirchhoffSaintVenantPlaneStress2DLaw",
        "variables": {"YOUNG_MODULUS": 210000.0, "POISSON_RATIO": 0.3, "DENSITY": 0.0},
    },
    "P": {
        "name": "PlaneStressJ2ProjectedLaw",
        "variables": {"YOUNG_MODULUS": 210000.0, "POISSON_RATIO": 0.3, "DENSITY": 0.0, "YIELD_STRESS": 235.0},
    },
    "C": {
        "name": "PlaneStressJ2ElastoPlasticLaw",
        "variables": {"YOUNG_MODULUS": 210000.0, "POISSON_RATIO": 0.3, "DENSITY": 0.0, "YIELD_STRESS": 235.0,
                      "SHELL_CL_ISOTROPIC_HARDENING_MODULUS": 0.0},
    },
    "S": {
        "name": "SmallStrainIsotropicPlasticityPlaneStressVonMisesVonMises",
        "variables": {"YOUNG_MODULUS": 210000.0, "POISSON_RATIO": 0.3, "DENSITY": 0.0, "YIELD_STRESS": 235.0,
                      "HARDENING_CURVE": 3, "FRACTURE_ENERGY": 1000.0},
    },
}

MESH_TRI = """Begin ModelPartData
End ModelPartData

Begin Properties 1
End Properties

Begin Nodes
    1   0.0   0.0   0.0
    2   10.0  0.0   0.0
    3   10.0  10.0  0.0
    4   0.0   10.0  0.0
End Nodes

Begin Elements {element}
    1  1  1 2 3
    2  1  1 3 4
End Elements

Begin SubModelPart Shell
    Begin SubModelPartNodes
        1
        2
        3
        4
    End SubModelPartNodes
    Begin SubModelPartElements
        1
        2
    End SubModelPartElements
End SubModelPart

Begin SubModelPart AllNodes
    Begin SubModelPartNodes
        1
        2
        3
        4
    End SubModelPartNodes
End SubModelPart
"""

MESH_QUAD = """Begin ModelPartData
End ModelPartData

Begin Properties 1
End Properties

Begin Nodes
    1   0.0   0.0   0.0
    2   10.0  0.0   0.0
    3   10.0  10.0  0.0
    4   0.0   10.0  0.0
End Nodes

Begin Elements {element}
    1  1  1 2 3 4
End Elements

Begin SubModelPart Shell
    Begin SubModelPartNodes
        1
        2
        3
        4
    End SubModelPartNodes
    Begin SubModelPartElements
        1
    End SubModelPartElements
End SubModelPart

Begin SubModelPart AllNodes
    Begin SubModelPartNodes
        1
        2
        3
        4
    End SubModelPartNodes
End SubModelPart
"""

MAIN = """import KratosMultiphysics as KM
import KratosMultiphysics.ConstitutiveLawsApplication
import KratosMultiphysics.ShellConstitutiveLawsApplication
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

if __name__ == "__main__":
    with open("ProjectParameters.json", "r") as parameter_file:
        parameters = KM.Parameters(parameter_file.read())
    StructuralMechanicsAnalysis(KM.Model(), parameters).Run()
"""


def materials(inner_cfg, thickness=2.0, npts=5):
    inner = INNER[inner_cfg]
    return {
        "properties": [
            {
                "model_part_name": "Structure.Shell",
                "properties_id": 1,
                "Material": {
                    "constitutive_law": {
                        "name": "ThicknessIntegratedIsotropicConstitutiveLaw",
                        "thickness_integration_points": npts,
                    },
                    "Variables": {"THICKNESS": thickness, "DENSITY": 0.0},
                    "Tables": {},
                },
                "sub_properties": [
                    {
                        "properties_id": 11,
                        "Material": {
                            "constitutive_law": {"name": inner["name"]},
                            "Variables": inner["variables"],
                            "Tables": {},
                        },
                    }
                ],
            }
        ]
    }


def displacement_process(ux, uy, uz, interval=(0.0, "End")):
    return {
        "python_module": "assign_vector_variable_process",
        "kratos_module": "KratosMultiphysics",
        "process_name": "AssignVectorVariableProcess",
        "Parameters": {
            "model_part_name": "Structure.AllNodes",
            "variable_name": "DISPLACEMENT",
            "interval": list(interval),
            "value": [ux, uy, uz],
            "constrained": [True, True, True],
        },
    }


def rotation_process(rx, ry, rz, interval=(0.0, "End")):
    return {
        "python_module": "assign_vector_variable_process",
        "kratos_module": "KratosMultiphysics",
        "process_name": "AssignVectorVariableProcess",
        "Parameters": {
            "model_part_name": "Structure.AllNodes",
            "variable_name": "ROTATION",
            "interval": list(interval),
            "value": [rx, ry, rz],
            "constrained": [True, True, True],
        },
    }


def parameters(problem_name, processes, move_mesh=False):
    return {
        "problem_data": {
            "problem_name": problem_name,
            "parallel_type": "OpenMP",
            "start_time": 0.0,
            "end_time": 1.0,
            "echo_level": 1,
        },
        "solver_settings": {
            "solver_type": "Static",
            "model_part_name": "Structure",
            "domain_size": 3,
            "analysis_type": "non_linear",
            "echo_level": 1,
            "model_import_settings": {"input_type": "mdpa", "input_filename": "Mesh"},
            "material_import_settings": {"materials_filename": "StructuralMaterials.json"},
            "time_stepping": {"time_step": 0.125},
            "rotation_dofs": True,
            "compute_reactions": True,
            "move_mesh_flag": move_mesh,
            "builder_and_solver_settings": {"type": "block"},
            "convergence_criterion": "residual_criterion",
            "residual_relative_tolerance": 1e-08,
            "residual_absolute_tolerance": 1e-08,
            "max_iteration": 20,
            "linear_solver_settings": {"solver_type": "skyline_lu_factorization"},
        },
        "processes": {"constraints_process_list": processes, "loads_process_list": []},
        "output_processes": {
            "vtk_output": [
                {
                    "python_module": "vtk_output_process",
                    "kratos_module": "KratosMultiphysics",
                    "process_name": "VtkOutputProcess",
                    "Parameters": {
                        "model_part_name": "Structure",
                        "output_control_type": "step",
                        "output_interval": 1,
                        "file_format": "ascii",
                        "output_path": "vtk_output",
                        "save_output_files_in_folder": True,
                        "nodal_solution_step_data_variables": [
                            "DISPLACEMENT",
                            "REACTION",
                            "ROTATION",
                            "REACTION_MOMENT",
                        ],
                    },
                }
            ]
        },
    }


# membrane history: ex = 0.004 s, ey = 0.002 s, gamma = 0.002 s, s = sin(2 pi t)
# covers elastic loading, first yield, plastic loading, unloading, reverse reload
MEMBRANE_PROCS = [
    displacement_process(
        f"0.004*sin({TWO_PI}*t)*x + 0.001*sin({TWO_PI}*t)*y",
        f"0.002*sin({TWO_PI}*t)*y + 0.001*sin({TWO_PI}*t)*x",
        0.0,
    ),
    rotation_process(0.0, 0.0, 0.0),
]

# corotational rigid-body translation control: constant translation all steps,
# ROTATION dofs zero, move_mesh_flag = true so the corotational frame tracks
# the mesh. All force and moment reactions must remain numerically zero.
RIGID_PROCS = [
    displacement_process("0.7", "-0.4", "0.2"),
    rotation_process(0.0, 0.0, 0.0),
]

# corotational deformation control: the same affine membrane history
# sin(2 pi t) (0.004, 0.002, 0.002) at every step; steps 5-8 add a superposed
# rigid-body translation (0.3, -0.2, 0.1), which must not change the local
# section response. Reactions are compared against the independent section
# reference at every step (shell_reaction_comparison.csv).
DEFORM_PROCS = [
    displacement_process(
        f"0.004*sin({TWO_PI}*t)*x + 0.001*sin({TWO_PI}*t)*y",
        f"0.002*sin({TWO_PI}*t)*y + 0.001*sin({TWO_PI}*t)*x",
        0.0),
    rotation_process(0.0, 0.0, 0.0),
    displacement_process(
        f"0.004*sin({TWO_PI}*t)*x + 0.001*sin({TWO_PI}*t)*y + 0.3",
        f"0.002*sin({TWO_PI}*t)*y + 0.001*sin({TWO_PI}*t)*x - 0.2",
        "0.1", interval=(0.5, "End")),
]

# corotational rotation reproducer: pure rigid-body rotation about z
# (angle 0.6 t) imposed through the displacement field u = (R_z(0.6 t) - I) x,
# ROTATION dofs zero, move_mesh_flag = true. In the pinned corotational
# elements this produces a nonzero self-equilibrated reaction (see
# docs/modern_shell_integration_findings.md, deferred to Task 06b / upstream);
# the example is retained as a deterministic reproducer.
ROTATION_PROCS = [
    displacement_process(f"(cos(0.6*t)-1)*x - sin(0.6*t)*y", f"sin(0.6*t)*x + (cos(0.6*t)-1)*y", 0.0),
    rotation_process(0.0, 0.0, 0.0),
]


def write_example(name, element, mesh, inner_cfg, procs, readme, move_mesh=False):
    d = os.path.join(BASE, name, "source")
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "Mesh.mdpa"), "w") as f:
        f.write(mesh.format(element=element))
    with open(os.path.join(d, "StructuralMaterials.json"), "w") as f:
        json.dump(materials(inner_cfg), f, indent=4)
    with open(os.path.join(d, "ProjectParameters.json"), "w") as f:
        json.dump(parameters(name, procs, move_mesh), f, indent=4)
    with open(os.path.join(d, "MainKratos.py"), "w") as f:
        f.write(MAIN)
    with open(os.path.join(BASE, name, "README.md"), "w") as f:
        f.write(readme)
    print("wrote", name)


README_MEMBRANE = """# {name}

Prescribed affine membrane patch (10 mm x 10 mm square, thickness 2 mm) with
the modern shell element `{element}` and the upstream
`ThicknessIntegratedIsotropicConstitutiveLaw` wrapper (5 Simpson thickness
points) around `{law}`.

All displacement and rotation DOFs are prescribed:
  u_x = 0.004 sin(2 pi t) x + 0.001 sin(2 pi t) y
  u_y = 0.002 sin(2 pi t) y + 0.001 sin(2 pi t) x
  u_z = 0, rotations = 0
so the generalized section strain is uniform:
  (ex, ey, gamma_xy) = sin(2 pi t) * (0.004, 0.002, 0.002).

The history covers elastic loading, first yield (fy = 235 MPa), plastic
loading, unloading and reverse reloading over 8 steps. Reactions are written
to vtk_output and must equal the section resultants times the edge length,
N_xx * 10 on the x = 10 edge, etc., as verified in
results/modern_shell_integration/shell_reaction_comparison.csv against an
independent per-thickness-point reference.
"""

README_RIGID = """# {name}

Corotational rigid-body translation control for `{element}` with the
thickness-integrated wrapper around `{law}`. All 8 steps prescribe the pure
rigid-body translation (0.7, -0.4, 0.2) with ROTATION dofs = 0 and
move_mesh_flag = true so the corotational frame tracks the mesh. All force and
moment reactions must remain numerically zero (no spurious stress or plastic
history under rigid motion), verified in
results/modern_shell_integration/corotational_checks.csv.
"""

README_DEFORM = """# {name}

Corotational deformation control for `{element}` with the thickness-integrated
wrapper around `{law}`. All 8 steps prescribe the affine membrane history
sin(2 pi t) (0.004, 0.002, 0.002); steps 5-8 superpose an additional rigid-body
translation (0.3, -0.2, 0.1), which must not change the local section response.
Reactions on the x = 10 edge are compared against the independent
per-thickness-point section reference at every step in
results/modern_shell_integration/shell_reaction_comparison.csv.
"""

README_ROTATION = """# {name}

Deterministic reproducer for a corotational-element limitation (Task 06a
finding, deferred): `{element}` with the thickness-integrated wrapper around
`{law}`, subjected to a pure rigid-body rotation about z (angle 0.6 t) imposed
through the displacement field u = (R_z(0.6 t) - I) x, ROTATION dofs = 0,
move_mesh_flag = true. The pinned corotational transformation produces a
nonzero self-equilibrated reaction under this finite in-plane rotation
(recorded in results/modern_shell_integration/corotational_checks.csv). This
is an element-level corotational property, not a constitutive-interface
defect: the same wrapper and law give exact results in the linear elements
and at section level.
"""


def main():
    os.makedirs(BASE, exist_ok=True)
    with open(os.path.join(BASE, "README.md"), "w") as f:
        f.write("""# Modern shell validation examples (Task 06a)

Canonical examples qualifying the integration of the plane-stress constitutive
laws (elastic Kirchhoff control, `PlaneStressJ2ProjectedLaw`,
`PlaneStressJ2ElastoPlasticLaw`, stock `SmallStrainIsotropicPlasticityPlaneStressVonMisesVonMises`)
into the modern Kratos shell architecture: `CSDSG3ThickShellLinearElement3D3N`,
`MITCThickShellElement3D4N` and their corotational variants, all using the
upstream `ThicknessIntegratedIsotropicConstitutiveLaw` (5 Simpson
through-thickness points).

Each `source/` directory is a complete standard Kratos example (MainKratos.py,
ProjectParameters.json, StructuralMaterials.json, Mesh.mdpa) run with
StructuralMechanicsAnalysis from its own directory. Prescribed kinematics make
the section deformation exactly known; reactions are compared against an
independent per-thickness-point reference in
`results/modern_shell_integration/`.
""")

    linear = [
        ("csdsg3", "CSDSG3ThickShellLinearElement3D3N", MESH_TRI),
        ("mitc4", "MITCThickShellElement3D4N", MESH_QUAD),
    ]
    for tag, element, mesh in linear:
        for cfg, cfgname in (("E", "elastic"), ("P", "projected"), ("C", "constrained"), ("S", "stock")):
            name = f"{tag}_{cfgname}_patch"
            write_example(
                name, element, mesh, cfg, MEMBRANE_PROCS,
                README_MEMBRANE.format(name=name, element=element, law=INNER[cfg]["name"]))
    for tag, element, mesh in (("csdsg3", "CSDSG3ThickShellCorotationalElement3D3N", MESH_TRI),
                               ("mitc4", "MITCThickShellCorotationalElement3D4N", MESH_QUAD)):
        write_example(f"{tag}_corotational_rigid", element, mesh, "P", RIGID_PROCS,
                      README_RIGID.format(name=f"{tag}_corotational_rigid", element=element,
                                          law=INNER["P"]["name"]), move_mesh=True)
        write_example(f"{tag}_corotational_deformation", element, mesh, "P", DEFORM_PROCS,
                      README_DEFORM.format(name=f"{tag}_corotational_deformation", element=element,
                                           law=INNER["P"]["name"]), move_mesh=True)
        write_example(f"{tag}_corotational_rotation", element, mesh, "P", ROTATION_PROCS,
                      README_ROTATION.format(name=f"{tag}_corotational_rotation", element=element,
                                             law=INNER["P"]["name"]), move_mesh=True)


if __name__ == "__main__":
    main()
