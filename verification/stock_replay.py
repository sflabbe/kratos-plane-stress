"""Replay stock Kratos v10.4.3 plane-stress J2 and test its discrete flow equation.

Run from the repository root with: python -u -m verification.stock_replay
The replay and modal reference use the standard library. The experiment runner
also uses the pinned stock Kratos wheels for the new load paths.
"""

import csv
import hashlib
import json
import math
import platform
import sys
from contextlib import ExitStack
from dataclasses import dataclass
from importlib.metadata import version
from pathlib import Path
from tempfile import NamedTemporaryFile

ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT / "results/stock_s235/stresses.csv"
OUTPUT = ROOT / "results/stock_replay"
COMMIT = "96bad120e292818e24589cb5edc5a1237c89c550"
LAW = "SmallStrainIsotropicPlasticityPlaneStressVonMisesVonMises"
E, NU, FY = 210000.0, 0.30, 235.0
NORMAL = E / (1.0 - NU * NU)
COUPLING = NU * NORMAL
SHEAR = E / (2.0 * (1.0 + NU))
ZERO = (0.0, 0.0, 0.0)
TOLERANCES = (1e-4, 1e-6, 1e-8, 1e-10, 1e-12)
STOCK_TOLERANCE = TOLERANCES[0]
MATCH_LIMIT = 1e-8  # MPa
MAX_CORRECTIONS = 101  # Source default of 100 with iteration starting at zero.
ARCHIVED_STEPS = (1, 2, 4, 8, 16, 32, 64, 128, 256)
CONTROL_STEPS = (1, 4, 16, 64, 256)
REFINED_STEPS = 4096
PATHS = {
    "s235": ((0.002, 0.0, 0.0),),
    "pure_shear": ((0.0, 0.0, 0.004),),
    "equal_biaxial": ((0.0015, 0.0015, 0.0),),
    "mixed": ((0.002, -0.0003, 0.0015),),
    "nonproportional": ((0.002, 0.0, 0.0), (0.0014, 0.0012, -0.003)),
}
ELASTIC_CONTROL = (0.0001, -0.00003, 0.00007)
PACKAGES = (
    "KratosMultiphysics", "KratosConstitutiveLawsApplication",
    "KratosStructuralMechanicsApplication", "KratosLinearSolversApplication", "numpy",
)

Vector = tuple[float, float, float]


def add(a: Vector, b: Vector) -> Vector:
    return tuple(x + y for x, y in zip(a, b))


def subtract(a: Vector, b: Vector) -> Vector:
    return tuple(x - y for x, y in zip(a, b))


def scale(factor: float, vector: Vector) -> Vector:
    return tuple(factor * x for x in vector)


def dot(a: Vector, b: Vector) -> float:
    return sum(x * y for x, y in zip(a, b))


def max_difference(a: Vector, b: Vector) -> float:
    return max(abs(x - y) for x, y in zip(a, b))


def elastic(strain: Vector) -> Vector:
    x, y, shear = strain
    return NORMAL * x + COUPLING * y, COUPLING * x + NORMAL * y, SHEAR * shear


def compliance(stress: Vector) -> Vector:
    x, y, shear = stress
    return (x - NU * y) / E, (y - NU * x) / E, shear / SHEAR


def equivalent(stress: Vector) -> float:
    x, y, shear = stress
    return math.sqrt(x*x - x*y + y*y + 3.0*shear*shear)


def gradient(stress: Vector) -> Vector:
    x, y, shear = stress
    q = equivalent(stress)
    return (x - 0.5*y) / q, (y - 0.5*x) / q, 3.0*shear / q


@dataclass(frozen=True)
class Step:
    stress: Vector
    plastic: bool
    corrections: int | None = None


def replay(history, relative_tolerance=STOCK_TOLERANCE):
    """Rebuild the elastic trial from total strain and committed plastic strain."""
    limit = abs(relative_tolerance * FY)
    plastic_strain = ZERO
    for strain in history:
        stress = elastic(subtract(strain, plastic_strain))
        residual = equivalent(stress) - FY
        corrections = 0
        while residual > limit:
            if corrections == MAX_CORRECTIONS:
                raise RuntimeError(f"Replay exceeded the stock correction budget, F={residual} MPa")
            flow = gradient(stress)
            multiplier = max(0.0, residual / dot(flow, elastic(flow)))
            plastic_increment = scale(multiplier, flow)
            plastic_strain = add(plastic_strain, plastic_increment)
            stress = subtract(stress, elastic(plastic_increment))
            corrections += 1
            residual = equivalent(stress) - FY
        yield Step(stress, corrections > 0, corrections)


def modal_backward_euler(history):
    """Task 01 modal bisection generalized to arbitrary engineering strain increments."""
    stress = previous_strain = ZERO
    a = E / (3.0 * (1.0 - NU))
    b = 2.0 * SHEAR
    for strain in history:
        trial = add(stress, elastic(subtract(strain, previous_strain)))
        previous_strain = strain
        ratio = equivalent(trial) / FY
        plastic = ratio > 1.0
        stress = trial
        if plastic:
            x, y, shear = trial
            mean, difference = (x + y) / 2.0, (x - y) / 2.0
            lower, upper = sorted(((ratio - 1.0) / b, (ratio - 1.0) / a))
            for _ in range(65):
                kappa = (lower + upper) / 2.0
                q_squared = (mean / (1.0 + a*kappa))**2
                q_squared += 3.0 * (difference*difference + shear*shear) / (1.0 + b*kappa)**2
                if q_squared > FY*FY:
                    lower = kappa
                else:
                    upper = kappa
            kappa = (lower + upper) / 2.0
            m = mean / (1.0 + a*kappa)
            d = difference / (1.0 + b*kappa)
            stress = (m + d, m - d, shear / (1.0 + b*kappa))
        yield Step(stress, plastic)


def plastic_tensor_norm(vector: Vector) -> float:
    """Frobenius norm with gamma_xy/2 and the isochoric completion e_zz."""
    x, y, shear = vector
    return math.hypot(x, y, x + y, shear / math.sqrt(2.0))


def flow_diagnostics(plastic_increment: Vector, stress: Vector) -> dict:
    """Fit the final-state flow direction in engineering Voigt coordinates."""
    flow = gradient(stress)
    projection = dot(plastic_increment, flow)
    multiplier = projection / dot(flow, flow)
    residual = subtract(plastic_increment, scale(multiplier, flow))
    norm = math.hypot(*residual)
    tensor_norm = plastic_tensor_norm(residual)
    px, py, ps = plastic_increment
    gx, gy, gs = flow
    cross = (py*gs - ps*gy, ps*gx - px*gs, px*gy - py*gx)
    return {
        "lambda_fit": multiplier,
        "r_flow_euclidean": norm,
        "r_flow_euclidean_relative": norm / math.hypot(*plastic_increment),
        "flow_angle_deg": math.degrees(math.atan2(math.hypot(*cross), projection)),
        "r_flow_tensor": tensor_norm,
        "r_flow_tensor_relative": tensor_norm / plastic_tensor_norm(plastic_increment),
    }


def strain_history(targets, increments):
    """Uniform subdivision of each leg, retaining the exact corner strains."""
    steps, remainder = divmod(increments, len(targets))
    if not steps or remainder:
        raise ValueError("An equal positive number of increments per leg is required")
    start = ZERO
    for target in targets:
        change = subtract(target, start)
        for i in range(1, steps):
            yield add(start, tuple(x * i / steps for x in change))
        yield target
        start = target


@dataclass(frozen=True)
class Case:
    name: str
    strains: list[Vector]
    stock: list[Vector]
    stock_method: str
    path: str


def sha256_lf(path):
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def archived_cases():
    """Read Task 01 accepted strains and measured stock responses in CSV order."""
    archive_metadata = json.loads(ARCHIVE.with_name("metadata.json").read_text(encoding="utf-8"))
    archive_key = ARCHIVE.relative_to(ROOT).as_posix()
    if sha256_lf(ARCHIVE) != archive_metadata["sha256"][archive_key]:
        raise ValueError("Task 01 stresses.csv does not match its archived hash")
    groups = {}
    with ARCHIVE.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            if row["stage"] != "increment":
                continue
            name = "s235" if row["case"] == "baseline" else row["case"]
            key = name, int(row["increments"])
            groups.setdefault(key, []).append(row)
    expected = {(name, 1) for name in ("fracture_energy", "geometry_size")}
    expected.update(("s235", n) for n in ARCHIVED_STEPS)
    if set(groups) != expected:
        raise ValueError("Task 01 increment groups are incomplete")
    for (name, n), rows in groups.items():
        if [int(row["increment"]) for row in rows] != list(range(1, n + 1)):
            raise ValueError(f"Missing or out-of-order archived increments for {name}, N={n}")
        strains = [tuple(float(row[k]) for k in ("strain_x", "strain_y", "gamma_xy")) for row in rows]
        stress = [tuple(float(row[f"stock_{c}_mpa"]) for c in ("x", "y", "xy")) for row in rows]
        yield Case(name, strains, stress, "stock_archive", "s235")


def stock_wheel(history):
    """Execute the registered stock law with the Task 01 material and flags."""
    import KratosMultiphysics as KM
    import KratosMultiphysics.ConstitutiveLawsApplication  # Registers LAW.

    model = KM.Model()
    point = model.CreateModelPart("Point")
    info = point.ProcessInfo
    info.SetValue(KM.DOMAIN_SIZE, 2)
    info.SetValue(KM.STEP, 2)
    info.SetValue(KM.NL_ITERATION_NUMBER, 1)
    nodes = (point.CreateNewNode(1, 0, 0, 0), point.CreateNewNode(2, 1, 0, 0),
             point.CreateNewNode(3, 0, 1, 0))
    geometry = KM.Triangle2D3(*nodes)
    props = point.CreateNewProperties(1)
    material = {"YOUNG_MODULUS": E, "POISSON_RATIO": NU, "YIELD_STRESS": FY,
                "HARDENING_CURVE": 3, "FRACTURE_ENERGY": 1000.0, "DENSITY": 0.0}
    for key, value in material.items():
        props.SetValue(KM.KratosGlobals.GetVariable(key), value)
    law = KM.KratosGlobals.GetConstitutiveLaw(LAW).Clone()
    shape = KM.Vector(3, 1.0 / 3.0)
    law.InitializeMaterial(props, geometry, shape)
    if law.Check(props, geometry, info) != 0:
        raise RuntimeError("Stock material Check failed")

    params = KM.ConstitutiveLawParameters(geometry, props, info)
    strain, stress, matrix = KM.Vector(3), KM.Vector(3), KM.Matrix(3, 3)
    params.SetStrainVector(strain)
    params.SetStressVector(stress)
    params.SetConstitutiveMatrix(matrix)
    params.SetShapeFunctionsValues(shape)
    flags = KM.Flags()
    flags.Set(KM.ConstitutiveLaw.USE_ELEMENT_PROVIDED_STRAIN, True)
    flags.Set(KM.ConstitutiveLaw.COMPUTE_STRESS, True)
    flags.Set(KM.ConstitutiveLaw.COMPUTE_CONSTITUTIVE_TENSOR, False)
    params.SetOptions(flags)

    strain[0], strain[1], strain[2] = ELASTIC_CONTROL
    law.CalculateMaterialResponseCauchy(params)
    control = tuple(stress)
    if not all(map(math.isfinite, control)) or max_difference(control, elastic(ELASTIC_CONTROL)) > 1e-6:
        raise RuntimeError(f"Stock mixed-strain elastic control failed, stress={control}")

    stresses = []
    for i, total_strain in enumerate(history, start=2):
        info.SetValue(KM.STEP, i)
        strain[0], strain[1], strain[2] = total_strain
        law.InitializeMaterialResponseCauchy(params)
        law.CalculateMaterialResponseCauchy(params)
        result = tuple(stress)
        if not all(map(math.isfinite, result)):
            raise RuntimeError(f"Nonfinite stock stress at STEP={i}")
        law.FinalizeMaterialResponseCauchy(params)
        stresses.append(result)
    return stresses, control


def classify_stock(strains, stresses):
    """Recover the stock elastic/plastic branch from the prior measured state."""
    previous_strain = previous_stress = ZERO
    for strain, stress in zip(strains, stresses, strict=True):
        trial = add(previous_stress, elastic(subtract(strain, previous_strain)))
        yield Step(stress, equivalent(trial) - FY > STOCK_TOLERANCE * FY)
        previous_strain, previous_stress = strain, stress


FIELDS = (
    "case", "increments", "increment", "epsilon_x", "epsilon_y", "gamma_xy", "method",
    "relative_yield_tolerance", "local_corrections", "plastic",
    "sigma_x_mpa", "sigma_y_mpa", "tau_xy_mpa", "q_mpa", "yield_residual_mpa",
    "delta_epsilon_p_x", "delta_epsilon_p_y", "delta_gamma_p_xy",
    "lambda_fit", "r_flow_euclidean", "r_flow_euclidean_relative", "flow_angle_deg",
    "r_flow_tensor", "r_flow_tensor_relative",
    "delta_stock_inf_mpa", "delta_matching_be_inf_mpa", "delta_refined_be_inf_mpa",
)


def comparison_rows(case, method, tolerance, steps, reference, refined):
    n = len(case.strains)
    previous_strain = previous_stress = ZERO
    for i, (strain, step, stock, be) in enumerate(
        zip(case.strains, steps, case.stock, reference, strict=True), start=1,
    ):
        q = equivalent(step.stress)
        plastic_increment = subtract(subtract(strain, previous_strain),
                                     compliance(subtract(step.stress, previous_stress)))
        x, y, shear = strain
        sx, sy, tau = step.stress
        px, py, ps = plastic_increment
        row = {
            "case": case.name, "increments": n, "increment": i,
            "epsilon_x": x, "epsilon_y": y, "gamma_xy": shear,
            "method": method, "relative_yield_tolerance": tolerance,
            "local_corrections": step.corrections, "plastic": int(step.plastic),
            "sigma_x_mpa": sx, "sigma_y_mpa": sy, "tau_xy_mpa": tau, "q_mpa": q,
            "yield_residual_mpa": q - FY,
            "delta_epsilon_p_x": px, "delta_epsilon_p_y": py, "delta_gamma_p_xy": ps,
        }
        if step.plastic:
            row.update(flow_diagnostics(plastic_increment, step.stress))
        row.update(
            delta_stock_inf_mpa=max_difference(step.stress, stock),
            delta_matching_be_inf_mpa=max_difference(step.stress, be.stress),
            delta_refined_be_inf_mpa=max_difference(step.stress, refined[i * REFINED_STEPS // n - 1].stress),
        )
        previous_strain, previous_stress = strain, step.stress
        yield row


def compare_case(writer, case, refined):
    reference = list(modal_backward_euler(case.strains))
    stock = list(classify_stock(case.strains, case.stock))
    stock_replay = list(replay(case.strains))
    differences = [max_difference(real.stress, replayed.stress)
                   for real, replayed in zip(stock, stock_replay, strict=True)]
    worst = max(differences)
    if worst >= MATCH_LIMIT:
        raise RuntimeError(f"{case.name}, N={len(case.strains)}, replay mismatch of {worst:.12g} MPa")
    if any(a.plastic != b.plastic for a, b in zip(stock, stock_replay, strict=True)):
        raise RuntimeError(f"{case.name}, N={len(case.strains)}, replay branch mismatch")
    writer.writerows(comparison_rows(case, case.stock_method, STOCK_TOLERANCE, stock, reference, refined))
    writer.writerows(comparison_rows(case, "modal_be", None, reference, reference, refined))
    for tolerance in TOLERANCES:
        steps = stock_replay if tolerance == STOCK_TOLERANCE else replay(case.strains, tolerance)
        writer.writerows(comparison_rows(case, "replay", tolerance, steps, reference, refined))
    print(f"{case.name:15s} N={len(case.strains):3d}  {case.stock_method:13s}  "
          f"max component discrepancy {worst:.3e} MPa")
    return {"case": case.name, "increments": len(case.strains), "stock_method": case.stock_method,
            "worst_increment": differences.index(worst) + 1, "max_abs_component_mpa": worst}


def generate(comparison, metadata_path):
    packages = {name: version(name) for name in PACKAGES}
    if any(packages[name] != "10.4.3" for name in PACKAGES[:-1]):
        raise RuntimeError(f"Expected stock Kratos 10.4.3 packages, installed {packages}")
    refined = {name: list(modal_backward_euler(strain_history(targets, REFINED_STEPS)))
               for name, targets in PATHS.items()}
    summaries = []
    control_errors = []
    with comparison.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, FIELDS, lineterminator="\n")
        writer.writeheader()
        for case in archived_cases():
            summaries.append(compare_case(writer, case, refined[case.path]))
        for name, targets in PATHS.items():
            if name == "s235":
                continue
            resolutions = CONTROL_STEPS if len(targets) == 1 else (2, *CONTROL_STEPS[1:])
            for n in resolutions:
                strains = list(strain_history(targets, n))
                stresses, control = stock_wheel(strains)
                control_errors.append(max_difference(control, elastic(ELASTIC_CONTROL)))
                case = Case(name, strains, stresses, "stock_wheel", name)
                summaries.append(compare_case(writer, case, refined[name]))

    module_names = ("KratosMultiphysics", "KratosMultiphysics.ConstitutiveLawsApplication")
    imported_from = {name: Path(sys.modules[name].__file__).relative_to(sys.prefix).as_posix()
                     for name in module_names}
    metadata = {
        "task": "Task 02 stock plane-stress J2 integration scheme",
        "upstream_commit": COMMIT,
        "upstream_source_tree": f"https://github.com/KratosMultiphysics/Kratos/tree/{COMMIT}",
        "stock_law": LAW,
        "environment": {"os": platform.platform(), "python": sys.version, "packages": packages,
                        "module_paths_relative_to_python_prefix": imported_from},
        "commands": {
            "generate": r".\.venv-stock\Scripts\python.exe -u -m verification.stock_replay",
            "test": r".\.venv-stock\Scripts\python.exe -m unittest -v tests.test_stock_replay",
        },
        "material": {"young_modulus_mpa": E, "poisson_ratio": NU, "yield_stress_mpa": FY,
                     "hardening_curve": 3, "fresh_stock_fracture_energy_n_per_mm": 1000.0,
                     "fresh_stock_triangle_leg_mm": 1.0, "density": 0.0},
        "stock_response": {"stress_measure": "Cauchy", "first_step": 2, "nl_iteration_number": 1,
                           "use_element_provided_strain": True, "compute_constitutive_tensor": False,
                           "finalize_calls_per_increment": 1},
        "relative_yield_tolerances": TOLERANCES,
        "max_replay_corrections_per_increment": MAX_CORRECTIONS,
        "replay_match_limit_mpa": MATCH_LIMIT,
        "strain_paths": PATHS,
        "refined_modal_be_increments": REFINED_STEPS,
        "refined_modal_be_endpoints_mpa": {name: steps[-1].stress for name, steps in refined.items()},
        "stock_elastic_control": {"strain": ELASTIC_CONTROL, "last_stress_mpa": control,
                                  "fresh_runs_passed": len(control_errors),
                                  "maximum_component_error_mpa": max(control_errors)},
        "comparisons": summaries,
        "data_rows": (len(TOLERANCES) + 2) * sum(item["increments"] for item in summaries),
        "sha256_lf": {
            **{path.relative_to(ROOT).as_posix(): sha256_lf(path) for path in
               (ARCHIVE, ARCHIVE.with_name("metadata.json"), Path(__file__).resolve())},
            (OUTPUT / "comparison.csv").relative_to(ROOT).as_posix(): sha256_lf(comparison),
        },
    }
    metadata_path.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    return metadata


def main():
    OUTPUT.mkdir(parents=True, exist_ok=True)
    with ExitStack() as cleanup:
        pending = {}
        for name in ("comparison.csv", "metadata.json"):
            # On Windows, files moved out of a private temporary directory retain its ACL.
            with NamedTemporaryFile(dir=OUTPUT, prefix=f".{name}.", suffix=".tmp", delete=False) as stream:
                path = Path(stream.name)
            cleanup.callback(path.unlink, missing_ok=True)
            pending[name] = path
        metadata = generate(pending["comparison.csv"], pending["metadata.json"])
        for name, path in pending.items():
            path.replace(OUTPUT / name)
    print(f"Wrote {metadata['data_rows']} rows to {OUTPUT.relative_to(ROOT) / 'comparison.csv'} "
          f"after {metadata['stock_elastic_control']['fresh_runs_passed']} fresh stock runs")


if __name__ == "__main__":
    main()
