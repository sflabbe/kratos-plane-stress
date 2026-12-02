"""Archive executions for the three C02 verification gates."""
import argparse
import csv
import json
import os
from pathlib import Path

from scripts.taskc01b.campaign import Campaign, GALLERY, GALLERY_MODERN, PYTHON, ROOT, json_file

OUT = ROOT / "results/contact_qualification"
WORK = ROOT / ".build/taskc02"
DECKS = ROOT / "examples/contact_structural_mechanics/contact_qualification"


def module(campaign, name, target, *args, cwd=ROOT, prefix=None):
    return campaign.run(name, [*PYTHON, "-m", target, *args], cwd, prefix)


def setup(campaign):
    observer = Path(os.environ.get("C02_OBSERVER", ROOT / ".build/taskc01b/observer"))
    trace = Path(os.environ.get("C02_SECTION_TRACE", ROOT / ".build/task06b/observer"))
    os.environ["PYTHONPATH"] += os.pathsep + os.pathsep.join(map(str, (observer, trace, ROOT / "scripts/task06b")))
    return trace


def provenance(campaign, name):
    records = module(campaign, name, "scripts.taskc01b.modern", prefix="PROVENANCE ")
    if len(records) != 1:
        raise RuntimeError(f"Native provenance failed in {name}")
    result = records[0]
    result["cpu"] = next(line.split(":", 1)[1].strip() for line in Path("/proc/cpuinfo").read_text().splitlines()
                         if line.startswith("model name"))
    result["build_flags"] = [line for line in
        (Path(os.environ["KRATOS_INSTALL"]).parent / "build/CMakeCache.txt").read_text().splitlines()
        if line.startswith(("CMAKE_CXX_FLAGS:", "CMAKE_CXX_FLAGS_RELEASE:"))]
    for lib in ("libKratosCore.so", "AB2.so", "libKratosShellConstitutiveLawsCore.so", "libKratosShellContactCore.so"):
        assert result["mapped"][lib]["sha256"], lib
    json_file(campaign.out / ("metadata.json" if name == "baseline_provenance" else "metadata_final.json"), result)


def regression(campaign, phase, trace):
    provenance(campaign, phase+"_provenance")
    work = campaign.work
    contact_cases = ("normal_full_overlap", "normal_partial_overlap", "normal_no_overlap",
                     "friction_cycle", "normal_free_dofs")
    modern = sorted(p.name for p in GALLERY_MODERN.iterdir() if (p / "MainKratos.py").exists())
    if phase == "final":
        contact_cases = contact_cases[:2]
        modern = ("n01_full_tri", "n02_tri_slave", "f01_cycle_quad", "e01_free_quad",
                  "e02_flexible", "e03_projected", "e03_constrained")
    module(campaign, phase+"_portable_inputs", "unittest", "-v", "tests.test_contact_canonical_inputs")
    binary = work / "fixed_face_penalty"
    if phase == "baseline":
        campaign.run(phase+"_kernel_build", ["g++-13", "-std=c++17", "-O2", "-UNDEBUG",
            "-Iapplications/ShellContactApplication/custom_utilities",
            "applications/ShellContactApplication/tests/cpp_tests/test_fixed_face_penalty.cpp", "-o", binary])
    campaign.run(phase+"_kernel", [binary])
    module(campaign, phase+"_native_legacy", "unittest", "-v", "tests.test_contact_canonical_native")
    for case in contact_cases:
        target = campaign.stage(GALLERY / case / "source", phase+"_legacy_"+case)
        campaign.run(phase+"_legacy_"+case, [*PYTHON, "MainKratos.py"], target)
        if case in ("normal_full_overlap", "normal_partial_overlap"):
            observed = module(campaign, phase+"_area_"+case, "tests.observe_contact_baseline",
                              cwd=target, prefix="BASELINE_OBSERVATION ")
            pair = [r for r in observed if r["phase"] == "raw_pair"]
            steps = [r for r in observed if r["phase"] == "step"]
            expected = 100. if case == "normal_full_overlap" else 50.
            area = sum(r["weight_sum_mm2"] for r in pair)
            analytical = sum(r["reference_mm2"] for r in pair)
            force = sum(p["slave_contact_force_N"][2] for p in steps[-1]["pairs"]) if steps else None
            status = "PASS" if (force is not None and abs(area-expected) <= 1e-8
                                and abs(analytical-expected) <= 1e-8 and abs(force-10.) <= 1e-5) else "FAIL"
            json_file(campaign.out / f"{phase}_{case}.json",
                      dict(case=case, expected_area_mm2=expected, independent_pair_area_mm2=analytical,
                           raw_weight_area_mm2=area, raw_pairs=pair, final_contact_force_N=force, status=status))
    for case in modern:
        target = campaign.stage(GALLERY_MODERN / case, phase+"_"+case)
        campaign.run(phase+"_"+case, [*PYTHON, "MainKratos.py"], target)
    target = campaign.stage(GALLERY_MODERN / "n01_full_quad", phase+"_native")
    module(campaign, phase+"_native_modern", "scripts.taskc01b.probes", work / (phase+"_native.json"), cwd=target)
    module(campaign, phase+"_fused", "unittest", "-v",
           "tests.test_projected_combined_response", "tests.test_projected_task05b_contracts")
    if phase == "baseline":
        section_output = work / "section_history"
        section_output.mkdir(exist_ok=True)
        campaign.run("baseline_section_history",
                     [*PYTHON, "scripts/task06a1/history.py", section_output, trace])
    for name in ("b02_csdsg3", "b02_mitc4", "p01_csdsg3", "p01_mitc4"):
        target = campaign.stage(ROOT / "examples/structural_mechanics/modern_shell_benchmarks" / name,
                                phase+"_structural_"+name)
        campaign.run(phase+"_"+name, [*PYTHON, "MainKratos.py"], target)
    (campaign.out / f"{phase}_regression.log").write_text(
        "".join(f"{r['case']} exit={r['exit_status']} {r['log']}\n" for r in campaign.records), encoding="utf-8")


def supplement(campaign):
    from scripts.taskc01b.campaign import csv_file

    module(campaign, "gate_C_source_audit", "scripts.taskc02.source_audit", campaign.out / "C02-C")
    target = campaign.stage(GALLERY_MODERN / "e02_flexible", "C_historical_diagnostic")
    module(campaign, "gate_C_original_diagnostic", "scripts.taskc01b.lifecycle",
           campaign.work / "C_original_diagnostic.json", cwd=target)
    target = campaign.stage(DECKS / "c_continuation", "C_contact_material_ownership")
    if not module(campaign, "gate_A_contact_material_ownership", "scripts.taskc02.lifecycle", "ownership",
                  campaign.work / "A_contact_material_ownership.json", cwd=target):
        detail = json.loads((campaign.work / "A_contact_material_ownership.json").read_text())
        evidence = campaign.out / "C02-A/history_ownership_checks.csv"
        with evidence.open(encoding="utf-8", newline="") as stream:
            rows = [r for r in csv.DictReader(stream)
                    if r["owner"] not in {d["owner"] for d in detail["isolated_commits"]}]
        rows.extend(detail["isolated_commits"])
        csv_file(evidence, rows)
        summary_path = campaign.out / "C02-A/summary.json"
        summary = json.loads(summary_path.read_text())
        summary["rows"]["history_ownership_checks"] = len(rows)
        summary["isolated_contact_material_commits"] = detail["isolated_commits"]
        json_file(summary_path, summary)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("baseline", "A", "B", "C", "supplement", "audit", "review",
                                          "pressure", "final"))
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--work", type=Path, default=WORK)
    args = parser.parse_args()
    campaign = Campaign(args.out, args.work)
    trace = setup(campaign)
    try:
        if args.phase in ("baseline", "final"):
            regression(campaign, args.phase, trace)
        elif args.phase == "supplement":
            supplement(campaign)
        elif args.phase == "audit":
            module(campaign, "gate_C_source_audit_final", "scripts.taskc02.source_audit", campaign.out / "C02-C")
        elif args.phase == "review":
            module(campaign, "gate_C_final_tables", "scripts.taskc02.gate_c",
                   campaign.out / "C02-C", campaign.work)
        elif args.phase == "pressure":
            for nx in (2, 4):
                name = f"b_plate_{nx}x{nx}"
                target = campaign.stage(DECKS / name, "B_pressure_"+name)
                module(campaign, "gate_B_pressure_"+name, "scripts.taskc02.plate",
                       campaign.work / f"B_pressure_{nx}x{nx}.json", cwd=target)
            module(campaign, "gate_B_pressure_compare", "scripts.taskc02.gate_b", "pressure",
                   campaign.out / "C02-B", campaign.work)
        else:
            import importlib
            gate = importlib.import_module("scripts.taskc02.gate_"+args.phase.lower())
            gate.launch(campaign)
    finally:
        json_file(campaign.out / (args.phase+"_executions.json"), campaign.records)
    if args.phase not in ("A", "B", "C") and any(r["exit_status"] for r in campaign.records):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
