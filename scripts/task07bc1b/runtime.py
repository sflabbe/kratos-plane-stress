"""Verify mapped experiment libraries before executing one qualification program."""

import hashlib
import json
import os
from pathlib import Path
import runpy
import sys

from scripts.task07bb.portable import write
from scripts.task07bc1 import solver_controls  # Load Kratos plus the existing observers.


def inventory(overlay):
    seen = set()
    for line in Path("/proc/self/maps").read_text().splitlines():
        fields = line.split(maxsplit=5)
        if len(fields) == 6 and fields[5].startswith("/") and ".so" in fields[5]:
            path = Path(fields[5])
            if "Kratos" in path.name or path.name.startswith("task"):
                seen.add(path)
    libraries = {}
    for path in sorted(seen):
        if path.name in libraries:
            raise RuntimeError(f"Duplicate mapped library basename: {path.name}")
        with path.open("rb") as stream:
            libraries[path.name] = dict(path=str(path), sha256=hashlib.file_digest(stream, "sha256").hexdigest())
    for name in ("libKratosStructuralMechanicsCore.so",
                 next(n for n in libraries if n.startswith("KratosStructuralMechanicsApplication."))):
        if Path(libraries[name]["path"]).parent != overlay:
            raise RuntimeError(f"Unexpected {name} resolution: {libraries[name]}")
    baseline = json.loads(Path(os.environ["TASK07BC1B_BASELINE_MAP"]).read_text())
    for name, info in baseline.items():
        if name.startswith("task") or "StructuralMechanics" in name and "Contact" not in name:
            continue
        if libraries.get(name) != info:
            raise RuntimeError(f"Protected loaded library differs from baseline: {name}")
    return libraries


if __name__ == "__main__":
    module, out, *args = sys.argv[1:]
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    overlay = Path(os.environ["TASK07BC1B_OVERLAY"]).resolve()
    before = inventory(overlay)
    write(out/"mapped_libraries.json", before)
    print(f"Verified {len(before)} mapped libraries for {module} in {overlay}", flush=True)
    sys.argv = [module, str(out), *args]
    try:
        runpy.run_module(module, run_name="__main__")
    finally:
        if inventory(overlay) != before:
            raise RuntimeError("The mapped library inventory changed during the experiment.")
