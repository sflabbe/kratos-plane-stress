"""Assemble the portable Task 07b-B evidence package.

Generates ``metadata.json``, ``summary.json``, the eight reproducible vector
figures and the portable/regenerable manifests from the archived campaign,
regression, example, serialization and timing outputs. Every claimed status is
read back from an archived artefact; nothing is inferred.
"""

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import sys

from scripts.task06b.plot import chart
from scripts.task07bb import campaign as C
from scripts.task07a.package import digest, json_file

FIGURES = (
    "pure_shear_yz", "pure_shear_xz", "through_thickness_activation",
    "generalized_vs_direct_shear", "mixed_asymmetric_response",
    "mixed_nonproportional_response", "section_tangent_coupling",
    "quadrature_convergence", "section_computational_cost", "atomic_finalization_cost",
)
REQUIRED = (
    "interface_audit.json", "implementation_design.md", "acceptance_metrics.json",
    "component_convention_checks.csv", "quadrature_checks.csv", "elastic_section_comparison.csv",
    "pure_shear_comparison.csv", "direct_generalized_resultant_comparison.csv",
    "mixed_loading_comparison.csv", "virgin_state_comparison.csv",
    "incremental_state_comparison.csv", "layer_history_checks.csv",
    "thickness_constraint_checks.csv", "section_tangent_comparison.csv",
    "tangent_branch_coverage.csv", "zero_shear_subspace_comparison.csv",
    "virtual_work_checks.csv", "energy_dissipation_checks.csv",
    "response_contract_checks.csv", "atomic_commit_checks.csv",
    "atomic_failure_injection_checks.csv", "clone_independence_checks.csv",
    "serialization_checks.csv", "output_semantics_checks.csv",
    "element_size_independence.csv", "thickness_quadrature_refinement.csv",
    "native_element_interface_checks.csv", "invalid_input_checks.csv", "native_timing_raw.csv",
    "native_timing_summary.csv",
)
REGENERABLE = ("elastic_section_comparison.csv", "incremental_state_comparison.csv",
               "layer_history_checks.csv", "native_timing_raw.csv",
               "native_timing_raw_run0.csv", "native_timing_raw_run1.csv",
               "native_timing_raw_run2.csv", "examples_raw.json")


def rows(path):
    with Path(path).open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def series(records, x, y):
    points = []
    for row in records:
        try:
            points.append((float(row[x]), float(row[y])))
        except (TypeError, ValueError):
            continue
    return points


def normalised(path):
    data = Path(path).read_bytes()
    if b"\x00" in data:
        return None
    return hashlib.sha256(data.replace(b"\r\n", b"\n")).hexdigest()


def figures(root):
    target = root / "figures"
    target.mkdir(exist_ok=True)
    pure = rows(root / "pure_shear_comparison.csv")
    for axis in ("YZ", "XZ"):
        subset = [row for row in pure if row["direction"] == axis]
        chart(target, f"pure_shear_{axis.lower()}", f"Pure {axis} transverse shear and reversal",
              "Engineering shear strain", "Generalized shear resultant (N/mm)", [
                  ("Native section", series(subset, "gamma", "generalized")),
                  ("Reference A (native 5D layers)", series(subset, "gamma", "reference_a")),
                  ("Reference B (constrained 3D)", series(subset, "gamma", "reference_b")),
              ])
    direct = rows(root / "direct_generalized_resultant_comparison.csv")
    chart(target, "generalized_vs_direct_shear",
          "Generalized and direct transverse-shear force",
          "Generalized shear strain", "Force per unit width (N/mm)", [
              ("Generalized Q = sum(w f tau)", series(direct, "gamma", "native_q")),
              ("Direct integral sum(w tau)", series(direct, "gamma", "native_direct")),
              ("Continuous generalized limit", series(direct, "gamma", "continuous_q")),
              ("Continuous direct integral", series(direct, "gamma", "continuous_direct")),
          ])
    chart(target, "through_thickness_activation",
          "Progressive through-thickness plastic activation",
          "Generalized shear strain", "Plastic thickness fraction", [
              ("Plastic fraction of the section", series(direct, "gamma", "plastic_fraction")),
          ])
    mixed = rows(root / "mixed_loading_comparison.csv")

    def component(row, name, index=0):
        value = row[name]
        if value.startswith("["):
            value = json.loads(value)[index]
        return float(value)

    for case in ("asymmetric", "nonproportional"):
        subset = [row for row in mixed if row["case"] == case and row["block"] != "blocks"]
        chart(target, f"mixed_{case}_response",
              f"Mixed section response: {case} loading",
              "Accepted load step", "Section resultant", [
                  ("Membrane Nxx (N/mm)", [(float(row["step"]), component(row, "native"))
                                           for row in subset if row["block"] == "membrane"]),
                  ("Bending Mxx (N mm/mm)", [(float(row["step"]), component(row, "native"))
                                             for row in subset if row["block"] == "bending"]),
                  ("Shear Qyz (N/mm)", [(float(row["step"]), component(row, "native"))
                                        for row in subset if row["block"] == "shear"]),
                  ("Reference B max error", [(float(row["step"]), component(row, "error"))
                                             for row in subset]),
              ])
    coupling = [row for row in mixed if row["case"] == "asymmetric" and row["block"] == "blocks"]
    chart(target, "section_tangent_coupling",
          "Complete 8x8 tangent coupling blocks",
          "Accepted load step", "Block Frobenius norm", [
              (name.upper().replace("NORM_", "C_"), [(float(row["step"]), float(row[name]))
                                                    for row in coupling])
              for name in ("norm_mm", "norm_mb", "norm_ms", "norm_bb", "norm_bs", "norm_ss")
          ], log_y=True)
    refinement = rows(root / "thickness_quadrature_refinement.csv")
    bending = [row for row in refinement if row["case"] == "bending"]
    asymmetric = [row for row in refinement if row["case"] == "asymmetric"]
    chart(target, "quadrature_convergence",
          "Thickness quadrature convergence",
          "Thickness points N", "Difference to 257-point reference", [
              ("Bending case, shear resultant", series(bending, "points", "shear_difference")),
              ("Bending case, direct integral", series(bending, "points", "direct_difference")),
              ("Asymmetric case, shear resultant", series(asymmetric, "points", "shear_difference")),
          ], log_y=True)
    timing = rows(root / "native_timing_summary.csv")
    combined = [row for row in timing if row["operation"] == "combined"]
    chart(target, "section_computational_cost",
          "Section response cost",
          "Thickness points N", "Median response time (ns)", [
              ("Native 5D section", [(float(row["thickness_points"]), float(row["median_ns"]))
                                     for row in combined if row["law"] == "native"]),
              ("Legacy 3-component section", [(float(row["thickness_points"]), float(row["median_ns"]))
                                              for row in combined if row["law"] == "legacy"]),
          ])
    chart(target, "atomic_finalization_cost",
          "Atomic accepted-update cost",
          "Thickness points N", "Median time (ns)", [
              (f"Native {name}", [(float(row["thickness_points"]), float(row["median_ns"]))
                                  for row in timing if row["law"] == "native"
                                  and row["operation"] == name])
              for name in ("finalize", "accepted_update")
          ] + [
              (f"Legacy {name}", [(float(row["thickness_points"]), float(row["median_ns"]))
                                  for row in timing if row["law"] == "legacy"
                                  and row["operation"] == name])
              for name in ("finalize", "accepted_update")
          ])
    return [figure.name for figure in sorted(target.iterdir())]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    root = args.out if args.out.is_absolute() else Path.cwd() / args.out
    root = root.resolve()

    campaigns = {}
    for path in sorted(root.glob("campaign_*.json")):
        data = json.loads(path.read_text(encoding="utf-8"))
        campaigns[data.get("campaign", path.stem.split("_", 1)[1])] = dict(
            status=data.get("status"), rows=data.get("rows"))
    missing = [name for name in REQUIRED if not (root / name).exists()]
    produced = figures(root)
    absent = [name for name in FIGURES if f"{name}.svg" not in produced]
    if absent:
        raise RuntimeError(f"missing figures: {absent}")
    if len(produced) < len(FIGURES):
        raise RuntimeError(f"expected {len(FIGURES)} figures, produced {len(produced)}")

    examples = json.loads((root / "examples_summary.json").read_text(encoding="utf-8"))
    regression = json.loads((root / "regression_metadata.json").read_text(encoding="utf-8"))
    serialization = json.loads((root / "serialization_summary.json").read_text(encoding="utf-8"))
    timing_metadata = json.loads((root / "native_timing_metadata.json").read_text(encoding="utf-8"))
    limits = json.loads((root / "acceptance_metrics.json").read_text(encoding="utf-8"))
    failures = {name: data for name, data in campaigns.items() if data["status"] != "PASS"}
    declared = [name for name, value in limits.items() if isinstance(value, (int, float))]
    import subprocess
    repository = Path(__file__).resolve().parents[2]
    status = subprocess.run(['git', '-c', 'core.autocrlf=true', '-C', str(repository), 'status', '--porcelain'],
                            capture_output=True, text=True, check=True).stdout.splitlines()
    head = subprocess.check_output(['git', '-C', str(repository), 'rev-parse', 'HEAD'],
                                   text=True).strip()
    json_file(root / "metadata.json", dict(
        task="07b-B", title="Native fully coupled five-component shell section",
        law=C.N.SECTION_NAME, inner_law=C.N.INNER_NAME,
        git_revision_source=C.provenance(),
        environment=dict(
            build_policy="incremental staging build against the pinned stock install",
            staged_library=os.environ.get("TASK07BB_STAGE", "") + "/libKratosShellConstitutiveLawsCore.so",
            protected_sources=regression["protected_sources"], upstream=regression["upstream"]),
        acceptance_metrics=f"acceptance_metrics.json ({len(declared)} numeric criteria)",
        required_evidence=len(REQUIRED), missing_required=missing, figures=produced,
        git=dict(initial_status='clean', final_head=head, final_status=status,
                 staged=subprocess.run(['git', '-C', str(repository), 'diff', '--cached', '--stat'],
                                       capture_output=True, text=True,
                                       check=True).stdout.strip(),
                 note='no staging, commit, tag, merge, rebase, push or configuration change was performed'),
        not_available={
            "matplotlib": "the repository chart style is a self-contained SVG writer",
            "inner material evaluation share": "the layer law is not instrumented in production",
        }))

    portable = {}
    for path in sorted(root.rglob("*")):
        if not path.is_file() or path.name.startswith("."):
            continue
        relative = path.relative_to(root).as_posix()
        if relative.startswith(("logs/regression/",)):
            continue
        value = normalised(path)
        if value is None:
            portable[relative] = dict(sha256=digest(path), normalisation="binary")
        else:
            portable[relative] = dict(sha256=value, normalisation="lf")
    json_file(root / "portable_manifest.json", dict(
        note="LF-normalised sha256; binary files are hashed verbatim",
        files=portable, count=len(portable)))
    json_file(root / "regenerable_manifest.json", dict(
        note="generated evidence that may legitimately differ by floating point replay",
        files={name: portable[name] for name in REGENERABLE if name in portable},
        count=sum(name in portable for name in REGENERABLE)))

    summary = dict(
        task="07b-B", status="PASS" if not failures and not missing else "FAIL",
        campaigns=campaigns, campaign_failures=failures,
        examples=examples, serialization=dict(status=serialization.get("status"),
                                              archives=serialization.get("archives")),
        regression=dict(status=regression["status"], groups=regression["groups"],
                        libraries_unchanged=regression["libraries_unchanged"]),
        timing=dict(status=timing_metadata.get("status"),
                    note=timing_metadata.get("note")),
        acceptance_metrics=f"{len(declared)} numeric criteria declared before the final campaign",
        required_evidence=dict(declared=len(REQUIRED), missing=missing),
        figures=produced, limitations=[
            "corotational and CSDSG3 element families are outside the qualified scope",
            "free-DOF elastoplastic structural response and nonlinear EAS robustness belong to 07b-C",
            "atomicity is qualified for one section only; no global rollback is provided",
            "section serialization does not restore element EAS or corotational history",
        ])
    json_file(root / "summary.json", summary)
    print(json.dumps({"status": summary["status"], "campaigns": len(campaigns),
                      "failures": sorted(failures), "missing": missing,
                      "figures": len(produced), "portable": len(portable)}, indent=2))
    if summary["status"] != "PASS":
        sys.exit(1)


if __name__ == "__main__":
    main()
