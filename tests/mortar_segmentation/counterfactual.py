"""Run the cyclic-connectivity counterfactual on a temporary copy of the contact deck."""
import argparse
import json
import math
import os
from pathlib import Path
import runpy
import shutil
import tempfile

from KratosMultiphysics.StructuralMechanicsApplication import structural_mechanics_analysis

from tests import observe_contact_baseline as observer
from tests.test_stock_shell_contact import AREA_TOL, REACTION_TOL


ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "examples/contact_structural_mechanics/validation/normal_partial_overlap/source"
EXPECTED = (31.25, 6.25, 6.25, 6.25)
ORIGINAL = b"\n4 2 6 8 7"
PERMUTED = b"\n4 2 8 7 6"


def require_close(value, target, tolerance):
    if not math.isclose(value, target, rel_tol=0.0, abs_tol=tolerance):
        raise ValueError(f"{value} differs from {target} with absolute tolerance {tolerance}")


def run(output):
    pairs, steps = [], []

    def observe(phase, **data):
        if phase == "raw_pair":
            expected = EXPECTED[data["id"] - 1]
            for key in ("reference_mm2", "cell_area_mm2", "weight_sum_mm2"):
                require_close(data[key], expected, AREA_TOL)
            weights = [entry[2] for entry in data["samples_xy_weight"]]
            if not weights or not all(math.isfinite(weight) and weight > 0.0 for weight in weights):
                raise ValueError(f"Pair {data['id']} has invalid physical weights")
            pairs.append(data)
            if len(pairs) == len(EXPECTED):
                require_close(math.fsum(pair["weight_sum_mm2"] for pair in pairs), 50.0, AREA_TOL)
        elif phase == "step":
            steps.append(data)

    previous_emit = observer.emit
    previous_analysis = structural_mechanics_analysis.StructuralMechanicsAnalysis
    observer.emit = observe
    structural_mechanics_analysis.StructuralMechanicsAnalysis = observer.ObservationAnalysis
    initial_directory = Path.cwd()
    try:
        with tempfile.TemporaryDirectory(prefix="kratos-g01a-") as workdir:
            target = Path(workdir) / "source"
            shutil.copytree(SOURCE, target, ignore=shutil.ignore_patterns("vtk_output", "__pycache__"))
            mesh = target / "Mesh.mdpa"
            contents = mesh.read_bytes()
            if contents.count(ORIGINAL) != 1:
                raise ValueError("The original slave connectivity record was not found exactly once")
            mesh.write_bytes(contents.replace(ORIGINAL, PERMUTED))
            os.chdir(target)
            runpy.run_path("MainKratos.py", run_name="__main__")
    finally:
        os.chdir(initial_directory)
        observer.emit = previous_emit
        structural_mechanics_analysis.StructuralMechanicsAnalysis = previous_analysis

    if len(pairs) != len(EXPECTED):
        raise ValueError("Missing pre-solver pair data")
    if len(steps) != 4 or not all(step["converged"] for step in steps):
        raise ValueError("The original analysis did not converge at all four steps")
    for step in steps:
        reactions = step["reaction_N"]
        for master, slave in zip(reactions["master"], reactions["slave"]):
            require_close(master + slave, 0.0, REACTION_TOL)
    final = steps[-1]
    require_close(final["time"], 1.0, 1e-8)
    for pair, expected in zip(final["pairs"], EXPECTED, strict=True):
        require_close(pair["reference_overlap_mm2"], expected, AREA_TOL)
    require_close(math.fsum(pair["slave_contact_force_N"][2] for pair in final["pairs"]), 10.0, REACTION_TOL)
    for side, expected_z in (("master", 10.0), ("slave", -10.0)):
        for value, expected in zip(final["reaction_N"][side], (0.0, 0.0, expected_z)):
            require_close(value, expected, REACTION_TOL)
        for value in final["reaction_moment_Nmm"][side]:
            require_close(value, 0.0, REACTION_TOL)
    output.write_text(json.dumps({
        "original_slave_connectivity": [6, 8, 7],
        "temporary_slave_connectivity": [8, 7, 6],
        "pre_solver_pairs": pairs,
        "steps": steps,
    }, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    run(parser.parse_args().output.resolve())
