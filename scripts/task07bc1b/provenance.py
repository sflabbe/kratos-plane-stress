"""Verify the isolated patch, protected binaries and source provenance."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
from tempfile import TemporaryDirectory

from scripts.task07bb.portable import write
from scripts.task07bb.regression import source_state, upstream_state
from scripts.task07bc1b.build import FILES, PIN, git


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def capture(source, *argv):
    return subprocess.check_output(git(source, *argv)).decode()


def verify(out, work):
    root = Path.cwd()
    upstream = Path(os.environ["KRATOS_SOURCE"])
    patch = out/"mitc4_local_eas_experimental.patch"
    specification = read(out/"patch_metadata.json")
    assert sha(patch) == specification["patch_sha256"]
    with TemporaryDirectory(prefix="mitc4-pinned-") as temp:
        clean = Path(temp)
        for path in FILES:
            target = clean/path
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(subprocess.check_output(git(upstream, "show", f"{PIN}:{path}")))
            assert sha(target) == specification["files"][path.as_posix()]["baseline_sha256"]
        for option in (["--check"], []):
            subprocess.run(git(clean, "apply", *option, str(patch.resolve())), check=True)
        for path in FILES:
            assert sha(clean/path) == specification["files"][path.as_posix()]["experimental_sha256"]
    specification["applicability"] = "Read-only check and scratch application against exact pinned blobs passed"
    write(out/"patch_metadata.json", specification)
    print("Patch applies to the pinned source blobs and recreates the compiled candidate bytes")

    project = source_state(root)
    upstream_files = upstream_state(upstream)
    assert upstream_files["identical"] and all(item["identical"] for item in project.values())
    protected_paths = ("kratos/solving_strategies/strategies/residualbased_newton_raphson_strategy.h",
                       "kratos/solving_strategies/schemes/residualbased_incrementalupdate_static_scheme.h",
                       "applications/StructuralMechanicsApplication/custom_strategies/custom_schemes/"
                       "structural_mechanics_static_scheme.h")
    protected = {}
    for path in protected_paths:
        base = subprocess.check_output(git(upstream, "show", f"{PIN}:{path}"))
        digest = sha(upstream/path)
        assert digest == hashlib.sha256(base).hexdigest()
        protected[path] = digest
    dirty = capture(upstream, "diff", "--name-only", "HEAD").splitlines()
    write(out/"production_source_verification.json", {
        "project_production_files": project, "upstream_pinned_files": upstream_files,
        "solver_source_sha256": protected,
        "preexisting_upstream_modifications": {path: sha(upstream/path) for path in dirty},
        "contact_and_core_geometry_changes": "None introduced by this experiment",
    })
    for name, repo in (("project", root), ("upstream", upstream)):
        actual_index = capture(repo, "ls-files", "--stage")
        initial = (work/f"{name}_initial_index.txt").read_text(encoding="utf-8-sig")
        assert initial == actual_index
        print(f"{name} revision {capture(repo, 'rev-parse', 'HEAD').strip()}, index unchanged")
        if name == "upstream":
            actual_status = capture(repo, "status", "--short", "--branch")
            (out/f"{name}_final_status.txt").write_text(actual_status)
            initial_status = (out/f"{name}_initial_status.txt").read_text(encoding="utf-8-sig")
            assert actual_status == initial_status
            print(actual_status, end="")

    baseline = read(work/"baseline/environment_before/metadata.json")
    after = read(work/"baseline/environment_after/metadata.json")
    assert baseline == after
    overlay = read(work/"experimental/link_fingerprints.json")
    for lib in overlay:
        assert sha(Path(lib["path"])) == lib["sha256"]
    runs = {path.stem: read(path) for path in sorted((out/"runtime").glob("*.json"))}
    print(f"Verified the preserved Release binary fingerprints and {len(runs)} mapped-library inventories")
    write(out/"metadata.json", {
        "pinned_revision": PIN, "project_revision": capture(root, "rev-parse", "HEAD").strip(),
        "host": platform.platform(), "baseline_environment": baseline,
        "experimental_linked_libraries": overlay, "mapped_programs": runs,
        "compiler_version": subprocess.check_output(["g++-13", "--version"], text=True).splitlines()[0],
        "python_version": platform.python_version(),
        "eigen_version": subprocess.check_output(["dpkg-query", "-W", "-f=${Version}", "libeigen3-dev"],
                                                 text=True).strip(),
        "build_log": "logs/experimental_build.log",
        "threads": {key: os.environ[key] for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")},
        "git_indices_unchanged": True, "commits_created": False,
    })


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    verify(args.out, args.work)
