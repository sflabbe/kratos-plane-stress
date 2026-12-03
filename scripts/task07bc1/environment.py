"""Verify the runtime and pinned source without rebuilding Kratos."""

import argparse
import json
import os
from pathlib import Path
import re
import shlex

from scripts.task07bb.campaign import provenance
from scripts.task07bb.regression import source_state, upstream_state
from scripts.task07bb.portable import write

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/five_component_section_native"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    if args.compare:
        for name in ("metadata.json", "upstream_source_verification.json"):
            initial = json.loads((args.compare / name).read_text())
            final = json.loads((args.out / name).read_text())
            if initial != final:
                raise RuntimeError(f"Native environment or protected bytes changed: {name}")
        print("Loaded libraries, upstream Git objects and all eight project production files unchanged")
        return
    runtime = provenance()
    archived = json.loads((BASE / "regression_metadata.json").read_text())["libraries_after"]
    actual = runtime["loaded_libraries"]
    for path, digest in archived.items():
        if actual[Path(path).name] != {"path": path, "sha256": digest}:
            raise RuntimeError(f"Loaded library does not match archived fingerprint: {path}")
    print(json.dumps({Path(path).name: actual[Path(path).name] for path in archived}, indent=2))
    print(f"Verified {len(archived)} loaded library paths and SHA-256 digests")
    upstream = upstream_state(Path(os.environ["KRATOS_SOURCE"]))
    runtime["protected_sources"] = source_state(ROOT)
    runtime["thread_settings"] = {key: os.environ[key] for key in
                                  ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")}
    runtime["cpu_model"] = next(line.split(":", 1)[1].strip()
                                for line in Path("/proc/cpuinfo").read_text().splitlines()
                                if line.startswith("model name"))
    database = json.loads((Path(os.environ["KRATOS_BUILD"]) / "compile_commands.json").read_text())
    units = {
        "mitc_thick_shell_element_3D4N.cpp": "mitc_thick_shell_element_3D4N.cpp",
        "thickness_integrated_isotropic_constitutive_law.cpp": "thickness_integrated_isotropic_constitutive_law.cpp",
        # 07b-B substituted the new translation unit into this archived recipe.
        "thickness_integrated_plane_stress_j2_projected_5d_section_law.cpp": "plane_stress_j2_projected_law.cpp",
        "plane_stress_j2_projected_5d_law.cpp": "plane_stress_j2_projected_law.cpp",
    }
    runtime["compile_database_flags"] = {}
    for unit, recipe in units.items():
        entry = next((row for row in database if Path(row["file"]).name == recipe), None)
        if entry is None:
            runtime["compile_database_flags"][unit] = {
                "status": "UNAVAILABLE", "reason": "Filename is absent in the retained stock compile database",
            }
            continue
        argv = entry.get("arguments") or shlex.split(entry["command"])
        relevant = [flag for flag in argv if re.match(r"-O|^-DNDEBUG$|^-std=|^-fpic$|^-fPIC$|^-fopenmp$|^-f(no-)?unroll", flag)]
        runtime["compile_database_flags"][unit] = {
            "compiler": argv[0], "flags": relevant, "recipe_file": entry["file"],
            "provenance": "stock compile database" if unit == recipe else "07b-B staging recipe",
        }
    write(args.out / "upstream_source_verification.json", upstream)
    write(args.out / "metadata.json", runtime)
    if not upstream["identical"] or not all(item["identical"] for item in
                                            runtime["protected_sources"].values()):
        raise RuntimeError("Production source audit failed")
    print(f"Verified {len(upstream['files'])} upstream paths against pinned Git blobs")


if __name__ == "__main__":
    main()
