"""Assemble, qualify and hash the portable structural benchmark evidence."""
import argparse
import csv
import hashlib
import json
import math
import os
import statistics as stats
from collections import defaultdict
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

from definitions import CASES, EY, FY, METRICS, path, scales
from generate import CANONICAL, GALLERY, ROOT, dump
from reference import StructuralReference
from run import FILES, command, run_id, table

BASE_COLUMNS = ("run", "series", "case", "family", "law", "nx", "ny", "subdivisions", "layers", "alternate")
NORMAL_TABLES = tuple(sorted(set(FILES.values()))) + ("equilibrium_checks", "global_newton_history",
                "material_history_checks", "energy_diagnostics")


def partitions(rows, *keys):
    groups = defaultdict(list)
    for row in rows:
        groups[tuple(row[k] for k in keys)].append(row)
    return groups


def ensure_success(file):
    assert file.read_text(encoding="utf-8").splitlines()[-1] == "exit=0", file


def archive_regressions(out):
    directory = out / "regression"
    closure = out / "baseline_06a1"
    lines = []
    for root in (directory, closure):
        processes = list(csv.DictReader((root / "processes.tsv").open(encoding="utf-8"), delimiter="\t"))
        for item in processes:
            assert item["exit"] == "0", item
            name = item["case"]
            logs = list(root.glob(f"**/{name}.log"))
            assert logs, name
            ensure_success(logs[0])
            lines.append(f'{item["exit"]}\t{logs[0].relative_to(out).as_posix()}\t{item["argv"].strip()}')
    (out / "baseline_regression.log").write_text("exit\tlog\tcommand\n"+"\n".join(lines)+"\n",
                                                  encoding="utf-8", newline="\n")
    return len(lines)


def acceptance(data):
    checks = []

    def check(row, key, error, reference_scale, bound, unit):
        error = abs(error)
        value = error / reference_scale
        checks.append({k: row[k] for k in BASE_COLUMNS} |
                      dict(step=row.get("step"), metric=key, absolute_error=error, units=unit,
                           reference_scale=reference_scale, scaled_error=value, threshold=bound,
                           status="pass" if value <= bound else "outside_predeclared_tolerance"))

    for group in ("membrane_comparison", "bending_comparison", "combined_membrane_bending",
                  "plate_comparison", "corotational_comparison"):
        for row in data[group]:
            law, case = row["law"], row["case"]
            L, b, h, ky, my = scales(case)
            fy = FY*b*h
            if "local_modal_stress_error_MPa" in row:
                check(row, "commit_vs_independent_modal_BE", row["local_modal_stress_error_MPa"],
                      1., METRICS["material_stress_MPa"][law], "MPa")
            if row["series"] == "primary" and (case == "M01F" or (case == "M01" and law != "S")):
                check(row, "axial_force", row["Fx_N"]-row["ref_Fx_N"], fy, METRICS["m01_force_over_Fy"], "N")
                for v, s in (("U", L), ("V", b)):
                    check(row, v, row[f"{v}_mm"]-row[f"ref_{v}_mm"], EY*s,
                          METRICS["m01_displacement_over_yield_extension"], "mm")
            if row["series"] in ("primary", "mesh", "mesh_fine_steps", "thickness") and case in ("B01", "B02") and law != "S":
                check(row, "end_moment", row["My_Nmm"]-row["ref_My_Nmm"], my,
                      METRICS["bending_moment_over_My"], "N mm")
                check(row, "tip_axial_displacement", row["U_mm"]-row["ref_U_mm"], EY*L,
                      METRICS["bending_axial_displacement_over_yield_extension"], "mm")
                check(row, "tip_deflection_as_average_curvature", 2*(row["W_mm"]-row["ref_W_mm"])/L**2,
                      ky, METRICS["bending_curvature_over_ky"], "1/mm")
            if case == "P01" and law == "E" and row["nx"] == 12 and row["segment"] == 1 and row["endpoint"]:
                check(row, "elastic_center_w_Kirchhoff", row["W_mm"]-row["ref_W_mm"],
                      abs(row["ref_W_mm"]), METRICS["p01_fine_elastic_Kirchhoff_relative"], "mm")
            if case == "CRB" and row["segment"] == 1 and row["endpoint"] and law != "S":
                check(row, "small_moment_tip_rotation", row["Ry_rad"]-row["ref_Ry_rad"],
                      abs(row["ref_Ry_rad"]), METRICS["corotational_small_moment_rotation_relative"], "rad")
    for row in data["equilibrium_checks"]:
        L, b, h, _, _ = scales(row["case"])
        fy = FY*b*h
        for quantity, dim, scale in (("force", "N", fy), ("moment", "Nmm", fy*L)):
            error = max(abs(row[f"{quantity}_{axis}_{dim}"]) for axis in "xyz")
            bound = METRICS["equilibrium_force_over_Fy" if quantity == "force"
                            else "equilibrium_moment_over_Fy_L"]
            check(row, "global_"+quantity, error, scale, bound, "N" if quantity == "force" else "N mm")
    plate = [r for r in data["plate_comparison"] if r["series"] == "primary"]
    supports = {(r["run"], r["step"]): r["reaction_z_N"] for r in data["equilibrium_checks"]
                if r["case"] == "P01"}
    for pair in partitions(plate, "family", "step").values():
        by_law = {r["law"]: r for r in pair}
        if {"P", "C"} <= by_law.keys():
            p, c = by_law["P"], by_law["C"]
            _, b, h, _, _ = scales("P01")
            check(p, "P_C_plate_center_W", p["W_mm"]-c["W_mm"], h,
                  METRICS["p01_projected_constrained_center_mm_over_h"], "mm")
            check(p, "P_C_plate_total_reaction", supports[p["run"], p["step"]]-supports[c["run"], c["step"]], FY*b*h,
                  METRICS["p01_projected_constrained_reaction_over_Fy"], "N")
    return checks


def last_and_endpoints(records, data):
    endpoints = {}
    for name in set(FILES.values()):
        for row in data[name]:
            if row["endpoint"]:
                endpoints.setdefault(row["run"], []).append(row)
    mesh_rows, thickness_rows, step_rows = [], [], []
    dense = {}
    for n in (3, 5, 9, 17, 65, 257):
        ref = StructuralReference("B01", "P", n)
        for row in path("B01", 16):
            res = ref.advance(row["commands"])
            if row["endpoint"]:
                dense.setdefault(n, {})[row["segment"]] = res["ref_My_Nmm"]
    for record in records:
        series, case = record["series"], record["case"]
        rows = endpoints.get(record["run"]) or [record]
        for row in rows:
            base = {k: row[k] for k in BASE_COLUMNS}
            values = base | {k: v for k, v in row.items() if k not in BASE_COLUMNS}
            values = {k: v for k, v in values.items() if k not in
                      ("init_s", "solve_s", "linear_solve_s", "finalize_steps_s", "setup_predict_s",
                       "output_postprocess_s", "nonlinear_total_s", "cpu_affinity")}
            values.update(status=record["status"], accepted_steps=record["accepted_steps"],
                          rejected_at=record["rejected_at"], total_iterations=record.get("total_iterations"),
                          linear_solver_calls=record["linear_solver_calls"])
            if series in ("mesh", "mesh_fine_steps", "orientation") or (series == "primary" and case != "M01S"):
                dx, dy = CASES[case][0]/row["nx"], CASES[case][1]/row["ny"]
                aspect = (dx**2+dy**2)/abs(dx*dy) if row["family"] == "CSDSG3" else max(dx/dy, dy/dx)
                mesh_rows.append(values | dict(dx_mm=dx, dy_mm=dy, diagonal_mm=math.hypot(dx, dy),
                    aspect=aspect, aspect_definition="longest edge / shortest altitude" if row["family"] ==
                    "CSDSG3" else "long edge / short edge", orientation="+x/-x horizontal first edges",
                    diagonal="NW-SE" if row["alternate"] else ("SW-NE" if row["family"] == "CSDSG3" else "")))
            if case in ("B01", "B02") and row["law"] == "P" and series in ("primary", "thickness"):
                segment = row.get("segment")
                compare = (dense[257][segment] if case == "B01" and segment is not None else None)
                thickness_rows.append(values | dict(reference_type="native_and_independent_Simpson",
                    dense_section_My_Nmm=compare,
                    section_minus_dense_My_Nmm=row["ref_My_Nmm"]-compare if compare is not None else None))
            if series in ("primary", "increments") and case in ("M01S", "B01", "B02", "P01"):
                if row["law"] != "E":
                    step_rows.append(values)
    for n, res in dense.items():
        for segment, moment in res.items():
            thickness_rows.append(dict(case="B01", law="P", layers=n, segment=segment,
                reference_type="independent_Simpson_only", status="reference_evaluated", ref_My_Nmm=moment,
                dense_section_My_Nmm=dense[257][segment], section_minus_dense_My_Nmm=moment-dense[257][segment]))
    return mesh_rows, thickness_rows, step_rows


def performance(out, raw, cost_rows):
    measured = []
    for row in raw:
        if row["series"].startswith("timing_"):
            index = int(row["series"].split("_")[1])
            row["excluded_warmup"] = index < 2
            if not row["excluded_warmup"]:
                measured.append(row)
    median = []
    for (case, law), rows in partitions(measured, "case", "law").items():
        valid = [r for r in rows if r["status"] == "accepted"]
        record = dict(case=case, law=law, completed=len(valid), attempts=len(rows),
                      cpu_affinity=rows[0]["cpu_affinity"], status="complete" if len(valid) == len(rows) else "partial")
        for key in ("init_s", "solve_s", "linear_solve_s", "finalize_steps_s", "setup_predict_s",
                    "nonlinear_total_s", "output_postprocess_s", "linear_solver_calls"):
            numbers = [r[key] for r in valid]
            if numbers:
                record[f"{key}_median"] = stats.median(numbers)
                q = stats.quantiles(numbers, n=4, method="inclusive") if len(numbers) > 1 else [numbers[0]]*3
                record[f"{key}_iqr"] = q[2]-q[0]
        median.append(record)
    summaries = {(r["case"], r["law"]): r for r in median}
    for record in median:
        projected = summaries[record["case"], "P"].get("nonlinear_total_s_median")
        record["time_relative_to_projected"] = (record["nonlinear_total_s_median"]/projected
            if projected and "nonlinear_total_s_median" in record else None)
    table(out, "structural_timing_summary", median)

    reference_ids = {r["run"] for r in raw if r["series"] == "cost_reference" and r["status"] == "accepted"}
    lookup = {(r["case"], r["segment"]): r for r in cost_rows if r["run"] in reference_ids and r["endpoint"]}
    timings = partitions([r for r in raw if r["series"].startswith("cost_") and
                          r["series"] != "cost_reference"], "case", "law", "subdivisions")
    result = []
    for (case, law, n), rows in timings.items():
        complete = [r for r in rows if r["status"] == "accepted"]
        complete_ids = {r["run"] for r in complete}
        for segment in (2, 4):
            observed = [r for r in cost_rows if r["case"] == case and r["law"] == law and
                        r["subdivisions"] == n and r["endpoint"] and r["segment"] == segment and
                        r["run"] in complete_ids]
            ref = lookup.get((case, segment))
            result_row = dict(case=case, law=law, subdivisions=n, segment=segment,
                              complete_runs=len(complete), trials=len(rows), reference="matched_mesh_P_128")
            result_row["status"] = "available" if complete and observed and ref else "unavailable_no_complete_reference_or_solve"
            if complete and observed and ref:
                result_row["median_total_s"] = stats.median(r["nonlinear_total_s"] for r in complete)
                for key in ("Fx_N", "My_Nmm", "U_mm", "V_mm", "shear_tip_mm"):
                    computed = stats.median(r[key] for r in observed)
                    result_row[key] = computed
                    result_row["abs_error_"+key] = abs(computed-ref[key])
            result.append(result_row)
    table(out, "accuracy_vs_cost", result)
    return median


def milestones(data):
    results = {}
    for case in ("M01F", "M01", "M01S", "B01", "B02", "P01", "CRB"):
        series = "corotational" if case == "CRB" else "primary"
        selected = [r for r in data[FILES[case]] if r["case"] == case and r["series"] == series
                    and r["law"] == "P" and (case != "CRB" or r["subdivisions"] == 16)]
        for (family,), rows in partitions(selected, "family").items():
            observed = ("step", "segment", "Fx_N", "Fz_N", "My_Nmm", "U_mm", "V_mm", "W_mm",
                        "Ry_rad", "k_per_mm", "yielded_points", "material_points", "ref_My_Nmm")
            first = next((r["step"] for r in rows if r.get("yielded_points")), None)
            report = dict(first_plastic_step=first, endpoints=[{k: row[k] for k in observed if k in row}
                          for row in rows if row["endpoint"]])
            if case == "B01":
                previous, following = next((a, b) for a, b in zip(rows, rows[1:])
                                          if b["segment"] == 4 and a["My_Nmm"] > 0 >= b["My_Nmm"])
                fraction = previous["My_Nmm"]/(previous["My_Nmm"]-following["My_Nmm"])
                report["zero_moment_unload"] = {k: previous[k]+fraction*(following[k]-previous[k])
                                                for k in ("W_mm", "k_per_mm")}
            results.setdefault(case, {})[family] = report
    return results


def assemble(out, work):
    data = defaultdict(list)
    cost = []
    for file in sorted(work.glob("*.json")):
        record = json.loads(file.read_text())
        series = record["runs"][0]["series"]
        for key, rows in record.items():
            if series.startswith(("timing_", "cost_")) and key not in ("runs", "structural_timing_raw"):
                if key in FILES.values():
                    cost.extend(row for row in rows if row["endpoint"])
            else:
                data[key].extend(rows)
    campaigns = ("linear", "refinement", "spatial_fine", "corotational", "timing")
    for filename in campaigns + ("canonical", "provenance", "definitions", "observer_build", "generate", "baseline_06a1"):
        ensure_success(out / f"{filename}.log")
    outcomes = {r["run"]: r["status"] for r in data["runs"]}
    expected = []
    for group in campaigns:
        plan = json.loads((out / f"{group}_run_plan.json").read_text())
        ids = [run_id(spec) for spec in plan]
        log = (out / f"{group}.log").read_text()
        assert all(f"{name} status={outcomes[name]} " in log for name in ids), group
        expected.extend(ids)
    assert len(data["runs"]) == len(set(expected)) and set(expected) == outcomes.keys()
    for case, family in CANONICAL:
        ensure_success(out / "examples" / f"{case.lower()}_{family.lower()}.log")
    regressions = archive_regressions(out)
    checks = acceptance(data)
    table(out, "structural_acceptance", checks)
    mesh, thickness, increments = last_and_endpoints(data["runs"], data)
    for name, rows in (("mesh_refinement", mesh), ("thickness_refinement", thickness),
                       ("load_increment_refinement", increments)):
        table(out, name, rows)
    timing = performance(out, data["structural_timing_raw"], cost)
    for name in set(FILES.values()):
        for row in data[name]:
            if "local_modal_stress_error_MPa" in row:
                status = "observed_committed_history"
            elif row["law"] == "E":
                status = "elastic_control_no_plastic_history"
            elif row["law"] == "S":
                status = "stock_committed_layer_history_not_extracted"
            else:
                status = "response_only_refinement"
            row["material_history_status"] = status
    for key in NORMAL_TABLES + ("structural_timing_raw", "runs"):
        assert data[key], key
        table(out, key, data[key])
    failed = [r for r in checks if r["status"] != "pass"]
    reduced = partitions(failed, "case", "family", "law", "metric")
    max_failure = {"/".join(key): dict(rows=len(rows), max_ratio=max(r["scaled_error"]/r["threshold"] for r in rows))
                   for key, rows in reduced.items()}
    primary = [r for r in data["runs"] if r["series"] == "primary"]
    for row in primary:
        assert row["free_dofs"] > 0, row["run"]
    if (ROOT / ".git").exists():
        staged = command("git", "-C", str(ROOT), "diff", "--cached", "--name-status")
        assert not staged, staged
    if "KRATOS_SOURCE" in os.environ:
        source = os.environ["KRATOS_SOURCE"]
        native_status = command("git", "-C", source, "status", "--short", "--branch")
        initial = json.loads((out / "metadata.json").read_text())
        assert native_status.splitlines() == initial["source_status"]
        (out / "kratos_source_status_final.txt").write_text(native_status+"\n", encoding="utf-8", newline="\n")
    dump(out / "summary.json", dict(
        task="06b", canonical_examples_passed=len(CANONICAL), baseline_groups_passed=regressions,
        primary_accepted=sum(r["status"] == "accepted" for r in primary), primary_total=len(primary),
        primary_free_dofs=[min(r["free_dofs"] for r in primary), max(r["free_dofs"] for r in primary)],
        all_runs=len(data["runs"]), criteria_passed=len(checks)-len(failed), criteria_total=len(checks),
        criteria_outside_predeclared_tolerance=max_failure,
        rejected_runs=[{k: r[k] for k in ("run", "status", "rejected_at", "failure")}
                       for r in data["runs"] if r["status"] != "accepted"],
        maximum_equilibrium_force_over_Fy=max(r["force_over_Fy"] for r in data["equilibrium_checks"]),
        maximum_equilibrium_moment_over_FyL=max(r["moment_over_FyL"] for r in data["equilibrium_checks"]),
        maximum_equilibrium_absolute_force_N=max(abs(r[f"force_{a}_N"]) for a in "xyz" for r in data["equilibrium_checks"]),
        maximum_equilibrium_absolute_moment_Nmm=max(abs(r[f"moment_{a}_Nmm"]) for a in "xyz" for r in data["equilibrium_checks"]),
        history_local_modal_max_MPa={law: max(r["absolute_error"] for r in checks if r["law"] == law and
                  r["metric"] == "commit_vs_independent_modal_BE") for law in ("P", "C")},
        benchmark_milestones=milestones(data), timing=timing,
        external_validation="unavailable_for_matching_structural_assumptions",
        production_code_changed=False))
    from plot import figures
    figures(out)
    print(f"{len(primary)} primary runs, {len(data['runs'])} total runs, {regressions} baseline groups, "
          f"{len(CANONICAL)} canonical examples", flush=True)
    print(f"{len(checks)-len(failed)}/{len(checks)} dimensional checks within preregistered limits", flush=True)
    if max_failure:
        print("Outside preregistered limits", json.dumps(max_failure), flush=True)


def digest(path):
    return hashlib.sha256(path).hexdigest()


def entry(path, root):
    raw = path.read_bytes()
    result = dict(path=path.relative_to(root).as_posix(), bytes=len(raw), raw_sha256=digest(raw))
    if path.suffix in (".csv", ".log", ".json", ".txt", ".tsv", ".md", ".py", ".cpp",
                       ".mdpa", ".sh", ".svg", ".vtk", ".vtu", ".pvd") or path.name == ".gitignore":
        try:
            decoded = raw.decode("utf-8")
        except UnicodeDecodeError:
            return result
        if "\0" not in decoded:
            result["canonical_lf_sha256"] = digest(raw.replace(b"\r\n", b"\n").replace(b"\r", b"\n"))
    return result


def manifest(out, work):
    names = ("portable_evidence_manifest.json", "regenerable_output_manifest.json")
    required = [p for p in out.rglob("*") if p.is_file() and p.name not in names and
                "vtk_output" not in p.parts]
    required += [p for p in GALLERY.rglob("*") if p.is_file() and "__pycache__" not in p.parts]
    required += [p for p in Path(__file__).parent.iterdir() if p.suffix in (".py", ".sh", ".cpp")]
    required += [ROOT / f for f in (".gitignore", "WORK_PLAN.md", "docs/VERIFICATION_PLAN.md",
                                  "docs/structural_benchmark_findings.md") if (ROOT / f).is_file()]
    def portable(p):
        return (dict(scope="repository", **entry(p, ROOT)) if p.is_relative_to(ROOT)
                else dict(scope="output", **entry(p, out)))
    dump(out / names[0], dict(task="06b", files=[portable(p) for p in sorted(set(required))]))
    outputs = [p for p in out.rglob("*") if p.is_file() and "vtk_output" in p.parts]
    dump(out / names[1], dict(task="06b", files=[portable(p) for p in sorted(outputs)],
                             campaign_json=[entry(p, work) for p in sorted(work.glob("*.json"))]))
    verify(out, work)


def verify(out, work):
    portable = json.loads((out / "portable_evidence_manifest.json").read_text())
    for item in portable["files"]:
        root = ROOT if item["scope"] == "repository" else out
        path = root / item["path"]
        actual = entry(path, root)
        keys = set(actual)-{"raw_sha256", "bytes"} if "canonical_lf_sha256" in actual else set(actual)
        assert all(actual[k] == item[k] for k in keys), path
    large = json.loads((out / "regenerable_output_manifest.json").read_text())
    for item in large["files"]:
        root = ROOT if item["scope"] == "repository" else out
        assert entry(root / item["path"], root)["raw_sha256"] == item["raw_sha256"]
    for item in large["campaign_json"]:
        assert entry(work / item["path"], work)["raw_sha256"] == item["raw_sha256"]
    print(f"Verified {len(portable['files'])} portable files and "
          f"{len(large['files'])+len(large['campaign_json'])} regenerable files", flush=True)


def archive(out, target):
    manifest_path = out / "portable_evidence_manifest.json"
    portable = json.loads(manifest_path.read_text())["files"]
    baseline = ROOT / "results/modern_shell_integration/coverage_closure"
    previous_manifest = baseline / "portable_evidence_manifest.json"
    previous = json.loads(previous_manifest.read_text())
    files = {item["path"] for item in previous["entries"]}
    files.add(previous_manifest.relative_to(ROOT).as_posix())
    files.update(r["path"] for r in portable if r["scope"] == "repository")
    assert all(r["scope"] == "repository" for r in portable), "Archive the canonical evidence directory"
    files.update(p.relative_to(ROOT).as_posix() for p in (manifest_path, out / "regenerable_output_manifest.json"))
    target.parent.mkdir(parents=True, exist_ok=True)
    with ZipFile(target, "w", compression=ZIP_DEFLATED, compresslevel=6) as output:
        for name in sorted(files):
            output.write(ROOT / name, name)
    with ZipFile(target) as output:
        assert output.testzip() is None
        for row in portable:
            assert digest(output.read(row["path"])) == row["raw_sha256"], row["path"]
    print(f"Verified ZIP CRC and exact bytes for {len(portable)} required files", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("assemble", "manifest", "verify", "archive"))
    parser.add_argument("out", type=Path)
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    globals()[args.action](args.out.resolve(), args.work.resolve())
