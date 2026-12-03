"""Collate the executed B2 campaign and compare both distorted solver trajectories."""

import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path
import re
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from scripts.task07bb.portable import write
from scripts.task07bc1a.collect import rows, table
from scripts.task07bc1.fixtures import nodes
from scripts.task07bc1.operators import Operators


CASES = ("S03_coupled_bending_shear", "S03_subdivided")
LIMIT = 1e-6


def trajectories(out, data):
    observed = rows(data/"solver/strategy_eas_callbacks.csv")
    residuals = rows(data/"solver/global_newton_history.csv")
    baseline = rows(Path("results/mitc4_consistency_audit/distorted_trajectory_checks.csv"))
    op = Operators(nodes("distorted"))
    comparisons = []
    for case in CASES:
        prior = out/"baseline_native"/case
        old_trace = {int(r["iteration"]): r for r in rows(prior/"strategy_eas_callbacks.csv")}
        old_residual = {int(r["iteration"]): r for r in rows(prior/"global_newton_history.csv")}
        new_residual = {int(r["iteration"]): r for r in residuals if r["case"] == case}
        for r in [r for r in observed if r["case"] == case]:
            i = int(r["iteration"])
            old = old_trace[i]
            old_u = np.asarray(json.loads(old["u_at_assembly"]))
            old_du = np.asarray(json.loads(old["actual_newton_correction"]))
            new_u = op.rotation @ np.asarray(json.loads(r["nodal_target"]))
            new_du = op.rotation @ np.asarray(json.loads(r["nodal_correction"]))
            diagnosis = next((x for x in baseline if x["case"] == case and
                              x["iteration"] == str(i) and x["stage"] == "assembly"), {})
            comparisons.append(dict(
                case=case, iteration=i,
                baseline_assembly_target=old_u.tolist(), corrected_assembly_target=new_u.tolist(),
                baseline_correction=old_du.tolist(), corrected_correction=new_du.tolist(),
                scaled_assembly_target_difference=np.linalg.norm(op.scale*(new_u-old_u)),
                scaled_nodal_correction_difference=np.linalg.norm(op.scale*(new_du-old_du)),
                baseline_enhanced_residual=float(old["cached_residual_before"]),
                corrected_enhanced_residual=float(r["local_residual"]),
                baseline_free_residual=old_residual.get(i-1, {}).get("residual_solver_l2"),
                corrected_free_residual=new_residual.get(i-1, {}).get("residual_solver_l2"),
                baseline_alpha=old["callback_alpha_before"], corrected_alpha=r["trial_alpha"],
                corrected_rank=r["rank"], corrected_condition=r["condition"],
                corrected_min_h_scaled_sigma=r["min_scaled_h_sigma"],
                corrected_min_section_rank=r["min_section_rank"],
                corrected_local_corrections=r["local_corrections"],
                corrected_max_scaled_strain=r["max_scaled_section_strain"],
                corrected_branches=r["branches"], baseline_max_scaled_strain=diagnosis.get("max_scaled_strain"),
                baseline_condition=diagnosis.get("scaled_H_condition"),
                baseline_min_h_scaled_sigma=diagnosis.get("min_scaled_H_singular"),
                baseline_min_section_rank=diagnosis.get("min_section_rank"),
                linear_solve_status="Correction observed. Individual Skyline return flags are unavailable.",
                accepted_finalizations=0))
    table(out/"s03_trajectory_comparison.csv", comparisons)
    return comparisons


def figures(out, s03):
    target = out/"figures"
    target.mkdir(exist_ok=True)

    def save(fig, name):
        fig.tight_layout()
        fig.savefig(target/f"{name}.svg", metadata={"Date": None})
        plt.close(fig)

    baseline = rows(out/"baseline_reproduction.csv")
    solver = {r["case"]: r for r in rows(out/"free_dof_solver_controls.csv")}
    initial = next(float(r["fresh"]) for r in baseline if r["case"] == "S01_elastic" and
                   r["metric"] == "enhanced_residual")
    fig, ax = plt.subplots(figsize=(5.4, 3.4))
    ax.bar(("Pinned S01", "Local EAS S01"), (initial, float(solver["S01_elastic"]["enhanced_residual"])),
           color=("#756f69", "#246c84"))
    ax.axhline(2.1723859811891686e-9, color="black", ls=":", label="Acceptance limit")
    ax.set(yscale="log", ylabel="Enhanced residual norm (N/mm)")
    ax.legend()
    save(fig, "s01_residual")

    hist = rows(out/"local_newton_history.csv")
    fig, ax = plt.subplots(figsize=(6, 3.5))
    for case in ("square/P03", "square/P06", "distorted/P05"):
        subset = [r for r in hist if r["case"] == case and r["stage"] == "target"]
        ax.semilogy([int(r["iteration"]) for r in subset], [float(r["residual"]) for r in subset],
                    marker="o", label=case)
    ax.set(xlabel="Local Newton corrections", ylabel="Enhanced residual norm (N/mm)")
    ax.legend()
    save(fig, "local_newton")

    replicas = rows(out/"b1_b2_comparison.csv")
    x = np.arange(len(replicas))
    fig, ax = plt.subplots(figsize=(7, 3.6))
    for offset, field, label in ((-.17, "archived_b1_residual", "One assembly-reference update"),
                                 (.17, "b2_native_residual", "Native local equilibrium")):
        ax.bar(x+offset, [float(r[field]) for r in replicas], .32, label=label)
    ax.set(yscale="log", ylabel="Enhanced residual norm (N/mm)", xticks=x,
           xticklabels=("Partial membrane", "Membrane and shear", "Nonproportional"))
    ax.legend()
    save(fig, "b1_vs_native_b2")

    tangents = rows(out/"condensed_tangent_comparison.csv")
    fig, ax = plt.subplots(figsize=(6, 5))
    ax.scatter([float(r["max_best_fd_error"]) for r in tangents], np.arange(len(tangents)), s=15)
    ax.axvline(LIMIT, color="black", ls=":")
    ax.set(xscale="log", xlabel="Maximum best-step scaled relative error",
           yticks=np.arange(len(tangents)), yticklabels=[r["case"] for r in tangents])
    ax.tick_params(axis="y", labelsize=7)
    save(fig, "reduced_tangent_fd")

    rank = rows(out/"enhanced_rank_rejection_checks.csv")
    fig, ax = plt.subplots(figsize=(5.6, 3.4))
    for status, marker in (("ELIGIBLE", "o"), ("REJECTED", "x")):
        ids = [i for i, r in enumerate(rank) if r["status"] == status]
        ax.semilogy(ids, [min(json.loads(rank[i]["native_sigma"])) for i in ids], ls="none",
                    marker=marker, label=status.capitalize())
    ax.set(ylabel="Smallest scaled singular value", xlabel="R03 strain offset",
           xticks=np.arange(len(rank)), xticklabels=[r["offset"] for r in rank])
    ax.legend()
    save(fig, "enhanced_rank")

    fig, axes = plt.subplots(1, 2, figsize=(9, 3.5), sharey=True)
    for ax, case, label in zip(axes, CASES, ("One target", "Five subdivisions"), strict=True):
        selected = [r for r in s03 if r["case"] == case]
        for field, curve in (("baseline_enhanced_residual", "Pinned MITC4"),
                             ("corrected_enhanced_residual", "Local EAS")):
            ax.semilogy([r["iteration"] for r in selected], [r[field] for r in selected], marker="o", label=curve)
        ax.set(title=label, xlabel="Global correction number")
    axes[0].set_ylabel("Assembly enhanced residual (N/mm)")
    axes[0].legend()
    save(fig, "distorted_s03")

    fig, axes = plt.subplots(1, 2, figsize=(8, 3.3), sharey=True)
    callback = rows(out/"strategy_eas_callbacks.csv")
    for ax, case, label in zip(axes, CASES, ("One target", "Five subdivisions"), strict=True):
        selected = [r for r in callback if r["case"] == case and r.get("section_evaluations")]
        ax.bar([int(r["iteration"]) for r in selected], [int(r["section_evaluations"])-4 for r in selected])
        ax.set(title=label, xlabel="Global correction number")
    axes[0].set_ylabel("Additional section responses per assembly")
    save(fig, "additional_section_evaluations")


def assemble(out, data):
    merged = defaultdict(list)
    groups = ("campaign", "campaign-rank", "campaign-replicas", "campaign-cost", "solver", "lifecycle", "faults")
    for group in groups:
        for path in sorted((data/group).glob("*.csv")):
            merged[path.name].extend(rows(path))
        for path in sorted((data/group).glob("*.json")):
            shutil.copyfile(path, out/path.name)
    for row in merged["enhanced_rank_rejection_checks.csv"]:
        if row["status"] == "REJECTED":
            match = re.search(r"residual ([^,]+), tolerance ([^,]+), singular values", row["reason"])
            if match:
                row["native_residual"], row["native_tolerance"] = map(float, match.groups())
            row["backward_error_status"] = "Unavailable because the scaled block rejected before factorization."
    for filename, records in merged.items():
        table(out/filename, records)
    comparisons = trajectories(out, data)
    figures(out, comparisons)
    tangent = merged["condensed_tangent_comparison.csv"]
    eq = merged["local_equilibrium_checks.csv"]
    summary = dict(
        derivative_configurations=len(tangent),
        smooth_directions=sum(int(r["smooth_directions"]) for r in tangent),
        required_directions=sum(int(r["required_directions"]) for r in tangent),
        maximum_best_scaled_fd_error=max(float(r["max_best_fd_error"]) for r in tangent),
        max_reference_schur_error=max(float(r["reference_relative_error"]) for r in tangent),
        max_residual_acceptance_ratio=max(float(r["rho"]) for r in eq),
        max_corrections=max(int(r["local_corrections"]) for r in eq),
        solver_outcomes=json.loads((out/"solver_summary.json").read_text()),
        failure_injections=len(merged["local_failure_injection_checks.csv"]),
    )
    write(out/"summary.json", summary)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("data", type=Path)
    args = parser.parse_args()
    assemble(args.out, args.data)


if __name__ == "__main__":
    main()
