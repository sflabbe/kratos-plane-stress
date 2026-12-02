"""Reproduce true global rejections and quantify history before and after acceptance."""
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

from scripts.taskc01b.campaign import GALLERY, json_file
from scripts.taskc01b.generate import ELASTIC, LAWS, case, grid, make
from scripts.taskc02.gate_a import write_tables
from scripts.taskc02.oracle import METRICS, maxabs

PREFIX = [(2., .0), (25., .003), (60., .009), (90., .017),
          (110., .024), (120., .030), (130., .0375)]
CASES = {
    "friction": (ELASTIC, True, 4, (200., .046)),
    "opening": (ELASTIC, True, 4, (-140., .044)),
    "material_projected": (LAWS["projected"], False, 7, (235., .057)),
    "material_constrained": (LAWS["constrained"], False, 7, (235., .057)),
    "combined_projected": (LAWS["projected"], True, 7, (235., .057)),
    "combined_constrained": (LAWS["constrained"], True, 7, (235., .057)),
    "continuation": (LAWS["projected"], True, 7, (135., .042)),
}


def decks(root):
    template = json.loads((GALLERY / "normal_free_dofs/source/ProjectParameters.json").read_text())
    plate = grid("quad", (0., 10., 20.), (0., 10., 20.))
    for label, (law, friction, count, final) in CASES.items():
        name = "c_"+label
        steps = [dict(load=force, extension=extension) for force, extension in [*PREFIX[:count], final]]
        data = make(case(name, "C02-C", plate, plate, separation=.653, thickness=(.8, .5),
                         structure="plate", penalty=(200., 30., .3) if friction else (200., 0., 0.),
                         steps=steps, law=law, expectation="Use the C02-C observer to apply the iteration cap at the "
                         "specified attempt. The standard MainKratos.py launcher solves the uninterrupted loading path."),
                    template, root)
        data.update(fail_step=(count+1 if label != "continuation" else None),
                    accepts_plastic=law != ELASTIC, enable_friction=friction)
        json_file(root / name / "Case.json", data)
        yield label, root / name


def launch(campaign):
    from scripts.taskc02.run import DECKS, module

    out = campaign.out / "C02-C"
    out.mkdir(exist_ok=True)
    if (out / "lifecycle_audit.json").exists():
        # Audit files are portable source observations, independent of the numerical launchers.
        print("Using archived pinned-source lifecycle audit", flush=True)
    module(campaign, "gate_C_ambiguous_status", "scripts.taskc02.lifecycle", "status_control",
           campaign.work / "C_status_control.json")
    for label, source in decks(DECKS):
        for mode in ("standard", "guarded"):
            target = campaign.stage(source, f"C_{label}_{mode}")
            module(campaign, f"gate_C_{label}_{mode}", "scripts.taskc02.lifecycle", mode,
                   campaign.work / f"C_{label}_{mode}.json", cwd=target)
    module(campaign, "gate_C_qualification", "scripts.taskc02.gate_c", out, campaign.work)


def material_difference(a, b):
    if not a or not b:
        return {}
    assert tuple(a) == tuple(b), (a.keys(), b.keys())
    return {f"{key}_max_difference": maxabs(np.asarray(b[key])-a[key]) for key in a}


def accepted_state_hash(steps):
    payload = json.dumps(steps, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def collect(out, work):
    def read(label, mode):
        return json.loads((work / f"C_{label}_{mode}.json").read_text())

    success, failures, contacts, openings, materials, combined, replay, trace, attempts = ([] for _ in range(9))
    status_check = json.loads((work / "C_status_control.json").read_text())
    for label, (_, friction_enabled, _, _) in CASES.items():
        standard, guarded = (read(label, m) for m in ("standard", "guarded"))
        with_exit = {m: data["termination"] for m, data in (("standard", standard), ("guarded", guarded))}
        for mode, data in (("standard", standard), ("guarded", guarded)):
            trace.extend(dict(case=label, mode=mode, **r) for r in data["trace"])
            attempts.extend(dict(case=label, mode=mode, **r["solve"]) for r in data["attempts"])
        accepted_a, accepted_b = (d["accepted"] for d in (standard, guarded))
        same = accepted_a == accepted_b
        accepted_callbacks = all(
            sum(row["step"] == item["solve"]["step"] and row["event"] == event for row in result["trace"]) == 1
            for result, items in ((standard, accepted_a), (guarded, accepted_b)) for item in items
            for event in ("process_ExecuteFinalizeSolutionStep", "output_PrintOutput"))
        success.append(dict(case=label, matching_accepted_prefix=same, accepted_steps_standard=len(accepted_a),
                            accepted_steps_guarded=len(accepted_b),
                            standard_accepted_state_sha256=accepted_state_hash(accepted_a),
                            guarded_accepted_state_sha256=accepted_state_hash(accepted_b),
                            accepted_callbacks_exactly_once=accepted_callbacks,
                            status="PASS" if same and accepted_b and accepted_callbacks else "FAIL"))
        if label == "continuation":
            failed_guard = read("combined_projected", "guarded")
            reconstructed = failed_guard["accepted"] == accepted_b[:-1]
            replay.append(dict(case=label, same_prefix=reconstructed, independent_accepted_alternative=same,
                               original_model_termination=failed_guard["termination"],
                               fresh_final_step=accepted_b[-1]["solve"] if accepted_b else None,
                               fresh_accepted_state_sha256=accepted_state_hash(accepted_b),
                               uninterrupted_accepted_state_sha256=accepted_state_hash(accepted_a),
                               status="PASS" if reconstructed and same and guarded["termination"] == "completed" else "FAIL"))
            continue

        rejected = [d["attempts"][-1] for d in (standard, guarded)]
        a, b = rejected
        stop_correct = (a["solve"]["actual_solver_status"] is False and b["solve"]["actual_solver_status"] is False
            and a["finalized"] and a["output_written"] and not b["finalized"] and not b["output_written"]
            and with_exit == {"standard": "completed", "guarded": "unaccepted_step"}
            and len(guarded["attempts"]) == len(guarded["accepted"])+1
            and a["solve"] == b["solve"] and a["state_after_solve"] == b["state_after_solve"])
        failures.append(dict(case=label, standard=with_exit["standard"], guarded=with_exit["guarded"],
            standard_failed_finalized=a["finalized"], standard_failed_output=a["output_written"],
            guarded_failed_finalized=b["finalized"], guarded_failed_output=b["output_written"],
            last_step=b["solve"]["step"], last_native_status=b["solve"]["actual_solver_status"],
            same_failed_trial=a["state_after_solve"] == b["state_after_solve"],
            status="PASS" if stop_correct else "FAIL"))

        changed_contact = False
        if friction_enabled:
            pre = np.array(a["friction_before"]["native_probe"])
            trial = np.array(a["friction_after_solve"]["native_probe"])
            post = np.array(a["friction_after_finalize"]["native_probe"]) if a.get("friction_after_finalize") else trial
            protected = np.array(b["friction_after_solve"]["native_probe"])
            incompatible = maxabs(post-pre)
            tolerance = METRICS["lifecycle_friction_inference_absolute_N"]
            changed_contact = (maxabs(trial-pre) <= tolerance and maxabs(protected-pre) <= tolerance
                and incompatible >= METRICS["lifecycle_friction_discrimination_min_N"]
                and a["friction_after_finalize"]["oracle_max_error"] <= tolerance)
            target = openings if label == "opening" else contacts
            active = a["friction_after_solve"]["active_points_at_trial"]
            if label == "opening":
                changed_contact &= active == 0
            target.append(dict(case=label, state_observation="indirect, native RHS at fixed probe patterns",
                probe_rhs_before_failed_step_N=pre.tolist(), probe_rhs_after_solve_N=trial.tolist(),
                probe_rhs_after_standard_finalize_N=post.tolist(), guarded_terminal_probe_rhs_N=protected.tolist(),
                trial_active_points=active, pre_to_trial_probe_difference_N=maxabs(trial-pre),
                pre_to_standard_commit_probe_difference_N=incompatible, pre_to_guarded_probe_difference_N=maxabs(protected-pre),
                previous_committed_oracle_error_N=a["friction_after_solve"]["oracle_max_error"],
                committed_target_oracle_error_N=a["friction_after_finalize"]["oracle_max_error"],
                proposed_target_probe_error_N=maxabs(post-np.asarray(a["friction_after_solve"]["predicted_if_finalized"])),
                status="PASS" if changed_contact else "FAIL"))

        changed_material = False
        if a["material_before"]:
            pre, trial, post, safe = (a["material_before"], a["material_after_solve"], a["material_after_finalize"],
                                      b["material_after_solve"])
            drift, commit, retained = (material_difference(pre, d) for d in (trial, post, safe))
            changed_material = (max(pre["alpha"]) > 0. and
                drift["alpha_max_difference"] <= METRICS["lifecycle_committed_alpha_absolute"] and
                retained["alpha_max_difference"] <= METRICS["lifecycle_committed_alpha_absolute"] and
                commit["alpha_max_difference"] >= METRICS["lifecycle_plastic_discrimination_min"])
            materials.append(dict(case=label, state_observation="direct serialized committed assembly layers",
                max_alpha_before=max(pre["alpha"]), max_alpha_after_solve=max(trial["alpha"]),
                max_alpha_standard_finalize=max(post["alpha"]), max_alpha_guarded=max(safe["alpha"]),
                plastic_dissipation_before=max(pre["dissipation"]), plastic_dissipation_standard=max(post["dissipation"]),
                trial_changes=drift, standard_finalize_changes=commit, guarded_changes=retained,
                status="PASS" if changed_material else "FAIL"))
        if label.startswith("combined"):
            combined.append(dict(case=label, same_trial=stop_correct, friction_committed=changed_contact,
                                 plasticity_committed=changed_material,
                                 status="PASS" if stop_correct and changed_contact and changed_material else "FAIL"))
    failures.extend(status_check)
    groups = dict(failed_step_reproducer=attempts, finalization_call_trace=trace, friction_commit_comparison=contacts,
                  opening_history_comparison=openings, material_commit_comparison=materials,
                  combined_history_comparison=combined, fail_fast_success_controls=success,
                  fail_fast_failure_controls=failures, fresh_model_replay=replay)
    write_tables(out, groups)
    problems = {k: sum(row.get("status", "PASS") != "PASS" for row in rows) for k, rows in groups.items()}
    status = "FAIL" if any(problems.values()) else "PASS"
    json_file(out / "summary.json", dict(gate="C02-C", status=status, failed_checks=problems,
        evidence_rows={k: len(v) for k, v in groups.items()},
        actual_failure_cases=len(CASES)-1, scope="fail-fast verification termination before accepted-step finalization"))
    print(status, problems, flush=True)
    if status != "PASS":
        raise SystemExit(1)


if __name__ == "__main__":
    collect(*map(Path, sys.argv[1:]))
