"""Verify exact pinned, B and C blobs and record the protected source state."""

import argparse
import hashlib
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from scripts.task07bb.portable import write
from scripts.task07bb.regression import source_state, upstream_state
from scripts.task07bc1b.build import FILES, MITC, PIN, git
from scripts.task07bc1b.provenance import capture, read, sha

ARCHIVE = Path("results/mitc4_eas_local_equilibrium")
B_PATCH = ARCHIVE / "mitc4_local_eas_experimental.patch"
INCREMENTAL = "mitc4_reference_drilling_incremental.patch"
CUMULATIVE = "mitc4_reference_drilling_cumulative.patch"
PROTECTED = (
    "kratos/solving_strategies/strategies/residualbased_newton_raphson_strategy.h",
    "kratos/solving_strategies/schemes/residualbased_incrementalupdate_static_scheme.h",
    "applications/StructuralMechanicsApplication/custom_strategies/custom_schemes/"
    "structural_mechanics_static_scheme.h",
)


def snapshot(upstream):
    dirty = capture(upstream, "diff", "--name-only", "HEAD").splitlines()
    return {
        "project_production": source_state(Path.cwd()),
        "upstream_production": upstream_state(upstream),
        "upstream_owner_modifications": {name: sha(upstream / name) for name in dirty},
        "solver_source": {name: sha(upstream / name) for name in PROTECTED},
        "acceptance_driver": sha(Path("scripts/task07bc1b/acceptance.py")),
        "b_patch": sha(B_PATCH),
    }


def apply(source, patch):
    patch = patch.resolve()
    for flags in (("--check",), ()):
        subprocess.run(git(source, "apply", *flags, str(patch)), check=True)


def blobs(upstream, clean, retained_b):
    specification = read(ARCHIVE / "patch_metadata.json")
    assert sha(B_PATCH) == "1f8f00eaaa5ea7d8dd9e1bbc3b0ba678fda39b505266d2bceb1431ffc880982c"
    assert capture(upstream, "rev-parse", "HEAD").strip() == PIN
    for path in FILES:
        target = clean / path
        target.parent.mkdir(parents=True, exist_ok=True)
        pinned = subprocess.check_output(git(upstream, "show", f"{PIN}:{path}"))
        assert pinned == (upstream / path).read_bytes()
        assert hashlib.sha256(pinned).hexdigest() == specification["files"][str(path)]["baseline_sha256"]
        target.write_bytes(pinned)
    if retained_b is not None:
        apply(clean, B_PATCH)
        for path in FILES:
            assert sha(clean / path) == specification["files"][str(path)]["experimental_sha256"]
            assert (clean / path).read_bytes() == (retained_b / path).read_bytes()


def identity(out, work, upstream, phase):
    for name, repo in (("project", Path.cwd()), ("upstream", upstream)):
        status = capture(repo, "status", "--short", "--branch", "--untracked-files=all")
        revision = capture(repo, "rev-parse", "HEAD")
        index = capture(repo, "ls-files", "--stage")
        initial = work / f"{name}_git_identity.json"
        if phase == "before":
            write(initial, dict(revision=revision, index=index, status=status))
        else:
            saved = read(initial)
            assert (revision, index) == (saved["revision"], saved["index"])
            if name == "upstream":
                assert status == saved["status"]
        # The project initial snapshot predates creation of any deliverable.
        if name != "project" or phase != "before":
            label = "initial" if phase == "before" else "final"
            (out / f"{name}_{label}_status.txt").write_text(status, encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("before", "patches", "after"))
    parser.add_argument("out", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("retained_b", type=Path)
    args = parser.parse_args()
    upstream = Path(os.environ["KRATOS_SOURCE"])
    out, work = args.out, args.work
    if args.phase == "before":
        identity(out, work, upstream, "before")
        state = snapshot(upstream)
        assert state["upstream_production"]["identical"]
        assert all(row["identical"] for row in state["project_production"].values())
        write(work / "sources_before.json", state)
        with TemporaryDirectory() as temp:
            blobs(upstream, Path(temp), args.retained_b)
        print("Verified exact pinned and B blobs, B patch and protected sources")
    elif args.phase == "patches":
        spec = read(out / "patch_metadata.json")
        with TemporaryDirectory() as temp:
            pinned, b = Path(temp) / "pinned", Path(temp) / "b"
            blobs(upstream, pinned, None)
            blobs(upstream, b, args.retained_b)
            for base, filename in ((pinned, CUMULATIVE), (b, INCREMENTAL)):
                apply(base, out / filename)
            for path in FILES:
                assert (pinned / path).read_bytes() == (b / path).read_bytes()
                assert sha(b / path) == spec["patches"][CUMULATIVE]["files"][str(path)]["candidate_sha256"]
        print("Both patches apply and produce identical source bytes")
    else:
        identity(out, work, upstream, "after")
        before = read(work / "sources_before.json")
        after = snapshot(upstream)
        assert before == after
        spec = read(out / "patch_metadata.json")
        for path in FILES:
            assert sha(work / "candidate" / path) == spec["patches"][CUMULATIVE]["files"][str(path)]["candidate_sha256"]
        archived_b = read(ARCHIVE / "runtime/campaign-rank.json")
        mapped = {label: read(out / "runtime" / (label + ".json"))
                  for label in ("A", "b_libraries", "c_element")}
        c_link = {Path(item["path"]).name: item["sha256"]
                  for item in read(out / "runtime/C_link.json") if Path(item["path"]).parent == work / "overlay"}
        structural = [name for name in mapped["A"] if name.startswith((
            "libKratosStructuralMechanicsCore.", "KratosStructuralMechanicsApplication."))]
        for name in structural:
            assert mapped["b_libraries"][name]["sha256"] == archived_b[name]["sha256"]
            assert mapped["c_element"][name]["sha256"] == c_link[name]
            assert len({configuration[name]["sha256"] for configuration in mapped.values()}) == 3
        b_source = (args.retained_b / MITC).read_text()
        c_source = (work / "candidate" / MITC).read_text()
        for begin, end in (
            ("class EnhancedSystem", "MITCThickShellElement3D4N<TKinematics>::Initialize("),
            ("void MITCThickShellElement3D4N<TKinematics>::CalculateLocalEAS(", "    noalias(lhs) -= prod(kua, sensitivity);"),
            ("void MITCThickShellElement3D4N<TKinematics>::FinalizeLocalEAS(", "double MITCThickShellElement3D4N<TKinematics>::CalculateEquivalentShearModulus("),
        ):
            assert all(marker in b_source and marker in c_source for marker in (begin, end)), begin
            assert b_source.split(begin, 1)[1].split(end, 1)[0] == c_source.split(begin, 1)[1].split(end, 1)[0], begin
        write(out / "production_source_verification.json", dict(
            before=before, after=after, protected_sources_unchanged=True,
            git_indices_unchanged=True, commits_created=False,
            checked_enhanced_algorithm_unchanged=True, authored_compiled_blobs_match=True,
            actual_libraries={"pinned_A": "runtime/A.json", "archived_B": "runtime/b_libraries.json",
                              "candidate_C": "runtime/c_element.json"},
            incremental_production_files=[str(MITC), str(MITC.with_suffix(".hpp"))]))
        print("Verified unchanged protected sources, repository revisions and Git indices")


if __name__ == "__main__":
    main()
