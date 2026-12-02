"""Fingerprint and locate the pinned callbacks used by the C02-C audit."""
import hashlib
import os
from pathlib import Path
import sys

from scripts.taskc01b.campaign import ROOT, json_file

STRUCTURAL = "applications/StructuralMechanicsApplication"
SOURCES = {
    "kratos/python_scripts/analysis_stage.py": (
        "def RunSolutionLoop", "self._AdvanceTime()", "_ = self.SolveSolutionStep()",
        "self._GetSolver().Predict()", "self._GetSolver().InitializeSolutionStep()",
        "def FinalizeSolutionStep", "def OutputSolutionStep", "process.ExecuteFinalizeSolutionStep()",
        "process.ExecuteBeforeOutputStep()", "output_process.PrintOutput()"),
    f"{STRUCTURAL}/python_scripts/structural_mechanics_solver.py": (
        "def AdvanceInTime", "CloneTimeStep", "def SolveSolutionStep", "return is_converged",
        "def Predict", "def FinalizeSolutionStep", "self._GetSolutionStrategy().FinalizeSolutionStep()"),
    "kratos/solving_strategies/strategies/residualbased_newton_raphson_strategy.h": (
        "UpdateDatabase(", "InitializeNonLinIteration(", "FinalizeNonLinIteration(",
        "PostCriteria(", "CalculateReactions(p_scheme", "return is_converged", "p_scheme->FinalizeSolutionStep("),
    "kratos/solving_strategies/schemes/scheme.h": (
        "FinalizeSolutionStep(", "FinalizeSolutionStepAllEntities(rModelPart)"),
    "kratos/utilities/entities_utilities.cpp": (
        "void EntitiesUtilities::FinalizeSolutionStepAllEntities(", "FinalizeSolutionStep(r_process_info)"),
    f"{STRUCTURAL}/custom_elements/shell_elements/mitc_thick_shell_element_3D4N.cpp": (
        "FinalizeSolutionStep", "FinalizeNonLinearIteration", "mEAS", "FinalizeMaterialResponse",
        "ConstitutiveLawVector", 'rSerializer.save("A0"', 'rSerializer.save("A1"'),
    f"{STRUCTURAL}/custom_utilities/shellq4_corotational_coordinate_transformation.hpp": (
        "FinalizeSolutionStep", "FinalizeNonLinearIteration", "QN_conv", "RV_conv", "rSerializer.save"),
    "kratos/sources/model_part.cpp": ("CloneTimeStep", "CloneSolutionStep"),
}
LOCAL = "applications/ShellContactApplication/custom_conditions/fixed_pair_shell_contact_condition.h"
LOCAL_CLAIMS = ("FinalizeSolutionStep", "mHistory[i]", "InitializeNonLinearIteration", "cannot be cloned",
                "restart is not supported")


def hits(path, strings):
    data = path.read_bytes()
    lines = data.decode("utf-8").splitlines()
    return dict(sha256=hashlib.sha256(data).hexdigest(),
                locations={needle: [i for i, line in enumerate(lines, 1) if needle in line]
                           for needle in strings})


def inventory_row(state, owner, mutation, kind, snapshot, cloning, serialization, native, blocker):
    return dict(state=state, owner=owner, mutation=mutation, kind=kind, supported_snapshot=snapshot,
                copying_or_cloning=cloning, serialization=serialization, demonstrated_restoration=False,
                native_observation=native, boundary_or_blocker=blocker)


def audit(out):
    kratos = Path(os.environ["KRATOS_SOURCE"])
    data = {name: hits(kratos / name, patterns) for name, patterns in SOURCES.items()}
    data[LOCAL] = hits(ROOT / LOCAL, LOCAL_CLAIMS)
    if not data["kratos/python_scripts/analysis_stage.py"]["locations"]["_ = self.SolveSolutionStep()"]:
        raise RuntimeError("The audited base loop no longer discards the solve return")
    json_file(out / "lifecycle_audit.json", dict(
        pin="96bad120e292818e24589cb5edc5a1237c89c550", source_index=data,
        source_sequence=["advance step/time and clone nodal solution buffer", "apply processes and constraints",
            "change material properties if overridden", "Predict then InitializeSolutionStep",
            "strategy nonlinear iterations update state and check residual", "compute reactions",
            "MechanicalSolver returns actual bool from strategy", "standard stage discards returned bool",
            "solver finalization calls scheme and constitutive and condition finalization",
            "process ExecuteFinalizeSolutionStep and output callbacks"],
        demonstrated=["actual native solver Boolean false", "one Newton iteration at failing target",
            "standard finalization and PrintOutput", "changed committed friction and plasticity",
            "guarded path terminates before these callbacks", "accepted history reproduction with fresh model"],
        source_only=["corotational state mutation", "moving mesh when enabled", "cache lifecycle and process internals",
                     "scope of general serialization support"]))
    r = inventory_row
    states = [
        r("historical nodal data", "Node and solution-step buffer", "CloneTimeStep, constraints, scheme update",
          "committed prefix plus trial buffer", "per-variable read/write and historical indices", "buffer advances by cloning current slot",
          "ordinary model serialization supported", "accepted/trial nodal solutions read", "must restore every slot and variable"),
        r("time and buffer", "ModelPart and ProcessInfo", "AdvanceInTime increments STEP and clones time",
          "advanced trial metadata", "public reads for time/step/buffer", "partial copy is insufficient",
          "model serializer for supported entities", "rejected step/time remains advanced", "restore history linkage and data"),
        r("DOF configuration", "Node and Dof, builder", "process fixity, equation IDs and scheme update",
          "mixed configuration and trial values", "individual values, fixity and IDs readable", "Dof copy is not independent model",
          "model serializer for supported entities", "four active DOFs recorded", "identity and constraints must be retained"),
        r("current coordinates", "Node", "strategy prediction/update when move mesh enabled",
          "trial coordinates", "coordinates readable and writable", "model node copy is only a component",
          "geometry/node serialization supported", "move_mesh_flag=false for tested plates", "restore coordinates consistently with DOFs"),
        r("process information", "ProcessInfo", "advance, convergence and process callbacks",
          "trial counters and state", "individual data and time access", "partial copies do not capture all dependencies",
          "standard serialization for ProcessInfo", "STEP, TIME and nonlinear iteration recorded", "restore chain and flags"),
        r("corotational quaternion and rotation history", "Q4/T3 corotational transformation",
          "nonlinear iteration updates and accepted finalization", "trial plus converged values",
          "serialized trace inspection", "no independent contact-coupled clone demonstrated",
          "source provides orientation serialization", "source audit, linear plates tested", "capture both trial and converged fields"),
        r("EAS internal modes", "MITC4 element", "assembly and nonlinear iteration update, solution-step finalization",
          "trial and converged element modes", "diagnostic trace where serialized", "no restoration demonstrated",
          "element serializer includes EAS fields", "source audit", "full cache congruence with nodal state"),
        r("inner law state", "each J2 law instance per shell section layer",
          "material response and FinalizeMaterialResponse", "committed strain, plasticity and stress plus transient work",
          "read-only committed layer trace via serializer", "law-level clone exists", "law serialization exists",
          "committed plastic stress, strain, alpha and dissipation compared", "mapping each instance and incidental mutable counters"),
        r("thickness-integrated section history", "upstream wrapper per surface point",
          "element delegates to wrapper and per-layer material response", "committed layer objects and trial response",
          "read-only element trace", "wrapper Clone available, placement/state identity require verification",
          "serialized active wrapper blocks observed", "qualified active derived sections inspected", "restore same point ownership and wrapper state"),
        r("friction history", "contact condition and per-sample history vector", "FinalizeSolutionStep",
          "committed slip anchor, trial return is temporary", "inferred from native RHS; private fields",
          "single-array Clone explicitly rejected", "condition restart rejected",
          "trial unchanged, failed standard finalization changes anchor", "no supported snapshot/restore; future API required"),
        r("contact sample ownership", "contact condition", "reference initialization creates immutable projection and sample ordering",
          "fixed reference state plus sample history identity", "reference area and duplicate native quadrature probe",
          "V1 clone rejected", "V1 restart rejected", "per-sample independence inferred", "restore projection identity with history atomically"),
        r("solver and strategy state", "Newton strategy, scheme, criteria, builder and linear solver",
          "initialize/predict/iterate/finalize and reaction assembly", "matrix, residual, increments, caches and options",
          "selected status and trace only", "no supported full checkpoint demonstrated", "no full usable checkpoint established",
          "residual/linear-solve counts measured; reactions assembled", "rebuild or snapshot caches consistently"),
        r("external process state", "configured boundary, load and output processes",
          "initialize/finalize/output callbacks; possible external side effects", "process-specific",
          "no generic capture", "process-specific", "process-specific",
          "actual finalize and output callbacks traced", "isolate side effects until acceptance; opt-in rollback contract"),
    ]
    json_file(out / "rollback_state_inventory.json", dict(states=states,
        proposed_boundary="Snapshot the accepted state before AdvanceInTime. Isolate input, solve and output side effects "
            "until verified acceptance. Future rollback must restore every owner or reconstruct a fresh model.",
        future_acceptance=["known accepted prefix followed by rejected contact opening and combined plastic/sliding attempt",
            "state-by-state equality to pre-attempt snapshot including buffer, EAS and material/contact histories",
            "alternative continuation matches independently reconstructed accepted history",
            "no failed-output or duplicate process effects", "clone/restart contract and unsupported cases checked"]))
    print(f"Audited {len(data)} source files and {len(states)} state owners.", flush=True)


if __name__ == "__main__":
    audit(Path(sys.argv[1]))
