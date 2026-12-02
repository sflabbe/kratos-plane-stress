"""Generate deterministic, standalone StructuralMechanicsAnalysis decks."""
import argparse
import json
import shutil
from pathlib import Path

from definitions import BASE_MESH, BASE_SUBDIVISIONS, CASES, ELEMENTS, EQ_ABS, EQ_REL, LAWS, path

ROOT = Path(__file__).resolve().parents[2]
GALLERY = ROOT / "examples/structural_mechanics/modern_shell_benchmarks"
CANONICAL = tuple((case, family) for case in ("M01F", "M01", "B01", "B02", "P01")
                  for family in ("MITC4", "CSDSG3"))


def dump(location, data):
    location.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8", newline="\n")


def create(directory, case, family, law, nx, ny, subdivisions, layers=5, alternate=False):
    directory.mkdir(parents=True, exist_ok=True)
    length, width, h, description = CASES[case]
    corotational = case == "CRB"
    commands = path(case, subdivisions)
    dump(directory / "Benchmark.json", dict(case=case, family=family, law=law, length=length,
         width=width, thickness=h, layers=layers, mesh=[nx, ny], subdivisions=subdivisions,
         alternate=alternate, path=commands))
    template = ROOT / "examples/structural_mechanics/modern_shell_validation/mitc4_projected_patch/source"
    project = json.loads((template / "ProjectParameters.json").read_text())
    project["problem_data"].update(problem_name=case, end_time=len(commands), echo_level=0)
    project["solver_settings"].update(time_stepping={"time_step": 1.}, echo_level=0,
         move_mesh_flag=corotational, max_iteration=35, residual_relative_tolerance=EQ_REL,
         residual_absolute_tolerance=EQ_ABS)
    project["processes"] = {}
    project["output_processes"] = {}
    dump(directory / "ProjectParameters.json", project)
    materials = json.loads((template / "StructuralMaterials.json").read_text())
    shell = materials["properties"][0]
    shell["Material"]["Variables"]["THICKNESS"] = h
    shell["Material"]["constitutive_law"]["thickness_integration_points"] = layers
    inner = shell["sub_properties"][0]["Material"]
    inner["constitutive_law"]["name"] = LAWS[law]
    if law == "C":
        inner["Variables"]["SHELL_CL_ISOTROPIC_HARDENING_MODULUS"] = 0.
    if law == "S":
        inner["Variables"].update(HARDENING_CURVE=3, FRACTURE_ENERGY=1000.)
    dump(directory / "StructuralMaterials.json", materials)
    write_mesh(directory / "Mesh.mdpa", family, corotational, nx, ny, length, width, alternate)
    shutil.copyfile(Path(__file__).with_name("BenchmarkSetup.py"), directory / "BenchmarkSetup.py")
    (directory / "MainKratos.py").write_text(
        'from BenchmarkSetup import BenchmarkAnalysis\n\n\n'
        'if __name__ == "__main__":\n    BenchmarkAnalysis().Run()\n', encoding="utf-8", newline="\n")
    (directory / "README.md").write_text(
        f"# {case} {family}\n\n{description}. The mesh uses {nx} by {ny} cells, "
        f"a {length:g} by {width:g} mm midsurface and {h:g} mm thickness. "
        f"The material is `{LAWS[law]}` with {layers} Simpson points. "
        "See the gallery README for the boundary conditions and references.\n\n"
        "With the pinned Kratos installation on PYTHONPATH and LD_LIBRARY_PATH, "
        "run `OMP_NUM_THREADS=1 python3 -u MainKratos.py` from this directory.\n",
        encoding="utf-8", newline="\n")


def write_mesh(file, family, corotational, nx, ny, length, width, alternate):
    def node(i, j):
        return 1 + j * (nx + 1) + i

    nodes = [(node(i, j), length*i/nx, width*j/ny)
             for j in range(ny+1) for i in range(nx+1)]
    elements = []
    for j in range(ny):
        for i in range(nx):
            a, b, c, d = node(i, j), node(i+1, j), node(i+1, j+1), node(i, j+1)
            if family == "MITC4":
                elements.append((a, b, c, d))
            elif alternate:
                elements.extend(((a, b, d), (c, d, b)))
            else:
                elements.extend(((a, b, c), (c, d, a)))
    rows = ["Begin ModelPartData", "End ModelPartData", "Begin Properties 1", "End Properties",
            "Begin Nodes"]
    rows += [f"{i} {x:.17g} {y:.17g} 0" for i, x, y in nodes]
    rows += ["End Nodes", f"Begin Elements {ELEMENTS[family, corotational]}"]
    rows += [f"{i} 1 " + " ".join(map(str, e)) for i, e in enumerate(elements, 1)]
    rows += ["End Elements", "Begin Conditions PointLoadCondition3D1N"]
    rows += [f"{i} 1 {i}" for i, _, _ in nodes]
    rows.append("End Conditions")
    if corotational:
        rows.append("Begin Conditions PointMomentCondition3D1N")
        rows += [f"{len(nodes) + i} 1 {i}" for i, _, _ in nodes]
        rows.append("End Conditions")
    rows += ["Begin SubModelPart Shell", "Begin SubModelPartNodes"]
    rows += [str(i) for i, _, _ in nodes]
    rows += ["End SubModelPartNodes", "Begin SubModelPartElements"]
    rows += [str(i) for i in range(1, len(elements) + 1)]
    rows += ["End SubModelPartElements", "End SubModelPart"]
    file.write_text("\n".join(rows) + "\n", encoding="utf-8", newline="\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gallery", type=Path, default=GALLERY)
    args = parser.parse_args()
    for case, family in CANONICAL:
        create(args.gallery / f"{case.lower()}_{family.lower()}", case, family,
               "E" if case == "M01F" else "P", *BASE_MESH[case], BASE_SUBDIVISIONS[case])


if __name__ == "__main__":
    main()
