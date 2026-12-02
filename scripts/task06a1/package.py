"""Verify regression outcomes and build or check the portable evidence inventory."""
import argparse
import csv
import hashlib
import json
import re
import subprocess
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

ROOT = Path(__file__).resolve().parents[2]
EXAMPLES = Path("examples/structural_mechanics/modern_shell_validation")
NEW_EXAMPLES = Path("examples/structural_mechanics/modern_shell_coverage")
MANIFEST = "portable_evidence_manifest.json"
FIELDS = {"DISPLACEMENT": "mm", "ROTATION": "rad", "REACTION": "N", "REACTION_MOMENT": "N·mm"}
REQUIRED = {
    "metadata.json", "rotation_kinematics_audit.json", "rigid_motion_checks.csv", "rotation_refinement.csv",
    "rotation_covariance.csv", "section_tangent_comparison.csv", "section_tangent_branch_coverage.csv",
    "section_tangent_transition_checks.csv", "section_tangent_matrices.csv", "section_elastic_comparison.csv",
    "section_resultant_acceptance.csv", "shared_properties_history_checks.csv", "shared_properties_layer_checks.csv",
    "surface_gp_history_checks.csv", "acceptance_metrics.json", "coverage_summary.json", "test.log",
    "reproduction_commands.txt", "initial_git_status.txt", "final_git_status.txt",
    "regenerable_output_manifest.json", "canonical_nodal_fields.csv", "processes.tsv",
    "examples/CSDSG3_rigid_motion.log", "examples/MITC4_rigid_motion.log", "export_reproduction.log",
}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def json_file(path, data):
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8", newline="\n")


def records(path, delimiter=","):
    with path.open(newline="", encoding="utf-8") as file:
        return list(csv.DictReader(file, delimiter=delimiter))


def byte_hashes(path):
    data = path.read_bytes()
    try:
        decoded = data.decode("utf-8")
    except UnicodeDecodeError:
        return dict(bytes=len(data), raw_sha256=digest(data), encoding="binary")
    if "\x00" in decoded:
        return dict(bytes=len(data), raw_sha256=digest(data), encoding="binary")
    without_crlf = data.replace(b"\r\n", b"")
    endings = [name for name, present in (("CRLF", b"\r\n" in data), ("LF", b"\n" in without_crlf),
                                          ("CR", b"\r" in without_crlf)) if present]
    return dict(bytes=len(data), raw_sha256=digest(data), encoding="UTF-8",
                line_endings="+".join(endings) or "none",
                canonical_lf_sha256=digest(data.replace(b"\r\n", b"\n").replace(b"\r", b"\n")))


def vtk_fields(path):
    content = path.read_text(encoding="ascii")
    fields = {}
    for name in FIELDS:
        match = re.search(rf"^{name}\s+3\s+(\d+)\s+float\s*\n", content, re.M)
        assert match, (path, name)
        count = int(match[1])
        points = [tuple(map(float, line.split())) for line in content[match.end():].splitlines()[:count]]
        assert len(points) == count and all(len(point) == 3 for point in points)
        fields[name] = points
    return fields


def collect_examples(out):
    regression = out / "regression"
    runs = json.loads((regression / "example_run_summary.json").read_text(encoding="utf-8"))
    assert len(runs) == 14 and len({run["example"] for run in runs}) == 14
    extracted, examples, run_log_lines = [], [], []
    for run in runs:
        name = run["example"]
        directory = regression / "examples" / name
        log_path = directory / "run.log"
        assert run["exit"] == 0 and log_path.stat().st_size > 0
        assert run["log"] == digest(log_path.read_bytes())
        run_log_lines.append(f"{name}: exit={run['exit']} cwd={run['run_dir']} log={log_path.relative_to(out)}")
        input_paths = sorted((ROOT / EXAMPLES / name / "source").iterdir())
        inputs = {}
        for path in input_paths:
            if path.is_file():
                assert digest(path.read_bytes()) == digest((directory / path.name).read_bytes())
                inputs[path.relative_to(ROOT).as_posix()] = byte_hashes(path)
        files = []
        for vtk in sorted((directory / "vtk_output").glob("*.vtk")):
            step = int(vtk.stem.rsplit("_", 1)[1])
            fields = vtk_fields(vtk)
            for name_in_file, values in fields.items():
                extracted.extend((name, step, node, name_in_file, FIELDS[name_in_file], *vector)
                                 for node, vector in enumerate(values, 1))
            files.append(dict(relative_path=vtk.relative_to(out).as_posix(), **byte_hashes(vtk),
                              maximum_absolute_field_value={
                                  key: max(abs(component) for value in vectors for component in value)
                                  for key, vectors in fields.items()}))
        assert len(files) == run["n_vtk"] == 8
        examples.append(dict(example=name, expected_count=8, input_hashes=inputs, outputs=files))
    with (out / "canonical_nodal_fields.csv").open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(["example", "step", "node_id", "field", "unit", "x", "y", "z"])
        writer.writerows(extracted)
    regen = dict(category="regenerable output", included_in_portable_evidence=False,
                 command='bash scripts/task06a1/regression.sh "$FRESH_TASK06A1_OUT/regression"',
                 precondition='From repo root in Debian WSL, set FRESH_TASK06A1_OUT to a new directory and run mkdir "$FRESH_TASK06A1_OUT".',
                 expected_total_vtk_files=sum(row["expected_count"] for row in examples),
                 extracted_fields="canonical_nodal_fields.csv", examples=examples)
    json_file(out / "regenerable_output_manifest.json", regen)
    return runs, run_log_lines


def build_summary(out):
    runs, run_logs = collect_examples(out)
    regression = out / "regression"
    process_groups = [records(regression / "processes.tsv", "\t"), records(out / "processes.tsv", "\t")]
    assert [len(group) for group in process_groups] == [7, 8]
    assert all(row["exit"] == "0" for group in process_groups for row in group)
    test_counts = {}
    for name in ("native_constitutive", "qualification", "fused_contracts"):
        log = (regression / f"{name}.log").read_text(encoding="utf-8")
        test_counts[name] = int(re.search(r"^Ran (\d+) tests? ", log, re.M)[1])
        assert re.search(r"^OK$", log, re.M) and "skipped" not in log
    for name in ("shell_patch_comparison", "shell_bending_comparison", "shell_reaction_comparison",
                 "section_history_checks", "section_plastic_comparison", "section_tangent_comparison",
                 "element_history_checks"):
        # One legacy history row has an extra note column. In all datasets
        # listed here, the terminal field is the status.
        with (regression / f"{name}.csv").open(newline="", encoding="utf-8") as file:
            reader = csv.reader(file)
            header = next(reader)
            for row in reader:
                status = row[-1] if name == "section_history_checks" else row[header.index("status")]
                assert status in {"OK", "OK_STOCK_ELASTIC_STEP1", "OK_PS_NOT_EXPOSED"}, (name, status)
    rigid = records(out / "rigid_motion_checks.csv")
    compatible = [r for r in rigid if r["convention"] == "incremental_log"]
    covariance = records(out / "rotation_covariance.csv")
    assert all(row["status"] == "PASS" for row in compatible + covariance)
    tangent = records(out / "section_tangent_comparison.csv")
    cases = sorted({row["case"] for row in tangent})
    summary = {}
    for case in cases:
        candidates = [row for row in tangent if row["case"] == case and row["method"] == "central_fd"]
        def worst(row):
            return max(float(row[k]) for k in row
                       if k != "all_column_relative" and (k == "relative" or k.endswith("_relative")))
        row = min(candidates, key=worst)
        assert row["valid_columns"] == "8" and worst(row) <= 1e-6
        summary[case] = {key: float(row[key]) for key in ("step_scaled", "relative", "worst_column_relative",
                                                         "mixed_direction_relative", "coupling_norm_N_per_mm")}
        summary[case].update(branches=row["branches"], maximum_acceptance_error=worst(row))
    assert len(summary) == 6
    fields = records(out / "section_tangent_branch_coverage.csv")
    angles = sorted({float(r["flow_change_tensor_deg"]) for r in fields
                     if r["case"] == "nonproportional" and r["flow_change_tensor_deg"]})
    old_rotations = [r for r in records(regression / "corotational_checks.csv") if r["status"] == "FINDING_ROTATION_SPURIOUS"]
    assert len(old_rotations) == 16
    new_status = "ROTATION_CONSTRAINED_DIAGNOSTIC"
    shared = records(out / "shared_properties_history_checks.csv")
    surface = records(out / "surface_gp_history_checks.csv")
    resultants = records(out / "section_resultant_acceptance.csv")
    assert all(r["status"] == "PASS" for r in shared + surface + resultants)
    def maxima(rows, *keys):
        return {key: max(float(r[key]) for r in rows if r[key]) for key in keys}
    elastic = records(out / "section_elastic_comparison.csv")
    linear_rows = [r for r in elastic if r["law"] == "LinearElasticPlaneStress2DLaw"]
    stvk_historical = [r for r in elastic if r["law"] != "LinearElasticPlaneStress2DLaw" and r["amplitude"] == "1e-06"]
    json_file(out / "coverage_summary.json", dict(
        status="PASS", original_regressions=dict(canonical_examples=len(runs), linear_examples=8,
                                                 tests=test_counts, legacy_constrained_rotation_rows=len(old_rotations),
                                                 legacy_rotation_reclassification=new_status),
        compatible_rigid_motion=dict(accepted_steps=len(compatible), **maxima(
            compatible, "orientation_matrix_error", "maximum_translational_reaction_N",
            "maximum_rotational_reaction_N_mm", "maximum_material_stress_MPa",
            "maximum_committed_plastic_strain", "energy_equivalent_N_mm")),
        covariance=dict(pairs=4, accepted_steps=len(covariance), **maxima(
            covariance, "stress_error_MPa", "max_scaled_strain_difference", "rotated_nodal_force_error_N",
            "rotated_nodal_moment_error_N_mm", "max_plastic_history_difference",
            "public_surface_mises_covariance_error_MPa")),
        tangent=dict(cases=summary, nonproportional_tensor_angle_deg=angles,
                     omitted_B_negative_control_relative=float(next(r["relative"] for r in tangent
                         if r["method"] == "omitted_B_negative_control"))),
        elastic=dict(linear=maxima(linear_rows, "scaled_tangent_error", "central_FD_vs_returned_tangent"),
                     stvk_at_legacy_amplitude=maxima(stvk_historical, "legacy_unscaled_max_entry_difference",
                                                     "scaled_tangent_error", "central_FD_vs_returned_tangent")),
        history=dict(shared_properties_rows=len(shared), surface_gp_rows=len(surface),
                     surface_maxima=maxima(surface, "stress_error_MPa", "strain_error", "plastic_strain_error")),
        corrected_resultants={law: maxima([r for r in resultants if r["law"] == law],
                                          "N_error_N_per_mm", "M_error_N_mm_per_mm", "V_error_N_per_mm",
                                          "surface_mises_error_MPa", "max_error_over_tolerance")
                              for law in sorted({r["law"] for r in resultants})},
        unavailable_diagnostics=[
            "The linear elastic law has no plastic history.",
            "The MITC4 scalar drilling contribution is recorded on the elastic branch; projected inelastic covariance compares the full transformed residual and reactions.",
            "Internal work observable is an equivalent half-contraction; the test does not infer a plastic stored energy.",
            "Covariance covers the prescribed affine membrane histories on one flat element per family, with material strains at or below 0.0035."
        ]))
    lines = ["Task 06a.1 verification process record"]
    for group in process_groups:
        lines += [f"{r['case']}: exit={r['exit']} cwd={r['cwd']} argv={r['argv'].strip()}" for r in group]
    lines += run_logs
    lines += [f"Native unittest totals: {sum(test_counts.values())}", "Regenerable VTK files: 112",
              f"Compatible accepted rigid steps: {len(compatible)}", f"Covariance accepted steps: {len(covariance)}",
              "Verified six smooth targets in all eight columns and one mixed direction."]
    (out / "test.log").write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


def payload(out):
    required = {out / path for path in REQUIRED}
    assert all(path.is_file() for path in required), sorted(str(path) for path in required if not path.is_file())
    paths = {p for p in out.rglob("*") if p.is_file() and p.name != MANIFEST and
             "vtk_output" not in p.parts}
    for directory in (ROOT / EXAMPLES, ROOT / NEW_EXAMPLES, ROOT / "scripts/task06a1"):
        paths.update(p for p in directory.rglob("*") if p.is_file() and
                     "__pycache__" not in p.parts and "vtk_output" not in p.parts)
    paths.update(ROOT / p for p in (
        ".gitignore", "scripts/task06a/kratos_section.py", "scripts/task06a/element_harness.py",
        "scripts/task06a/section_verify.py", "scripts/task06a/element_verify.py", "scripts/task06a/run_examples.py",
        "scripts/check_native_install.py", "verification/scientific_reference.py", "verification/stock_replay.py",
        "results/stock_s235/stresses.csv", "results/stock_s235/metadata.json",
        "results/modern_shell_integration/metadata.json", "docs/modern_shell_integration_findings.md",
        "docs/VERIFICATION_PLAN.md",
    ))
    paths.update(ROOT / "tests" / f"{name}.py" for name in (
        "__init__", "common", "reference", "shell_patch", "test_canonical_inputs", "test_canonical_native",
        "test_native", "test_reference", "test_projected_combined_response", "test_projected_coverage_closure",
        "test_projected_qualification", "test_projected_task05b_contracts", "test_scientific_qualification",
    ))
    paths.update(p for p in (ROOT / "examples/structural_mechanics/validation").glob("**/source/*") if p.is_file())
    assert all(p.is_file() for p in paths)
    return sorted(p.relative_to(ROOT).as_posix() for p in paths)


def build_manifest(out):
    paths = payload(out)
    entries = [dict(path=p, **byte_hashes(ROOT / p)) for p in paths]
    json_file(out / MANIFEST, dict(category="portable required evidence", file_count=len(entries),
                                   manifest_self_hash="excluded to avoid recursion", entries=entries))


def verify_manifest(out, archive):
    manifest_path = out / MANIFEST
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    paths = payload(out)
    assert paths == [r["path"] for r in manifest["entries"]] and manifest["file_count"] == len(paths)
    visible = set(subprocess.check_output(
        ["git", "ls-files", "-c", "-o", "--exclude-standard", "-z"], cwd=ROOT).decode().split("\0"))
    manifest_relative = manifest_path.relative_to(ROOT).as_posix()
    assert set(paths + [manifest_relative]) <= visible, sorted(set(paths + [manifest_relative]) - visible)
    regen = json.loads((out / "regenerable_output_manifest.json").read_text(encoding="utf-8"))
    vtk_paths = {((out / item["relative_path"]).relative_to(ROOT)).as_posix()
                 for example in regen["examples"] for item in example["outputs"]}
    assert len(vtk_paths) == regen["expected_total_vtk_files"] and not vtk_paths.intersection(visible)
    raw_matches = 0
    for entry in manifest["entries"]:
        actual = byte_hashes(ROOT / entry["path"])
        if actual["raw_sha256"] == entry["raw_sha256"]:
            raw_matches += 1
            continue
        assert (entry["encoding"] == actual["encoding"] == "UTF-8" and
                entry["canonical_lf_sha256"] == actual["canonical_lf_sha256"]), entry["path"]
    if archive:
        with ZipFile(archive, "x", compression=ZIP_DEFLATED) as zip_file:
            for path in paths + [manifest_relative]:
                zip_file.write(ROOT / path, path)
        with ZipFile(archive) as zip_file:
            assert set(zip_file.namelist()) == set(paths + [manifest_relative])
            assert all(digest(zip_file.read(path)) == digest((ROOT / path).read_bytes())
                       for path in zip_file.namelist())
    print(f"Verified {len(paths)} required files ({raw_matches} raw byte matches), plus the manifest. "
          f"{len(vtk_paths)} VTK outputs are regenerable and excluded.")


def compare_reproduction(out, rerun):
    """Check fresh exported-only execution against the archived numerical evidence."""
    for location in ("regression/processes.tsv", "processes.tsv"):
        processes = records(rerun / location, "\t")
        for row in processes:
            assert row["exit"] == "0"
            print(f"{row['case']}: exit={row['exit']} cwd={row['cwd']}")
    expected = json.loads((out / "regenerable_output_manifest.json").read_text(encoding="utf-8"))
    files = [item for example in expected["examples"] for item in example["outputs"]]
    assert len(files) == expected["expected_total_vtk_files"]
    for item in files:
        path = rerun / item["relative_path"]
        assert digest(path.read_bytes()) == item["raw_sha256"], str(path)
    comparisons = sorted(out.glob("*.csv"))
    for path in comparisons:
        assert byte_hashes(rerun / path.name)["canonical_lf_sha256"] == byte_hashes(path)["canonical_lf_sha256"], path.name
    print(f"Export-only rerun matched {len(files)} VTK files by raw bytes "
          f"and {len(comparisons)} supplemental CSVs by canonical LF hash.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["summary", "manifest", "verify", "compare"])
    parser.add_argument("out", type=Path)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--rerun", type=Path)
    args = parser.parse_args()
    out = args.out.resolve()
    if args.action == "summary":
        build_summary(out)
    elif args.action == "manifest":
        build_manifest(out)
    elif args.action == "verify":
        verify_manifest(out, args.archive)
    else:
        if args.rerun is None:
            parser.error("compare requires --rerun")
        compare_reproduction(out, args.rerun)


if __name__ == "__main__":
    main()
