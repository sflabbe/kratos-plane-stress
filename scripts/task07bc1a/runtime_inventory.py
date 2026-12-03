"""Fingerprint Kratos and observer binaries mapped by the replay imports."""

import hashlib
import sys
from pathlib import Path

from scripts.task07bb.portable import write
from scripts.task07bc1 import solver_controls  # noqa: F401


def main(path):
    libraries = set()
    for line in Path("/proc/self/maps").read_text().splitlines():
        fields = line.split(maxsplit=5)
        if len(fields) == 6 and fields[5].startswith("/"):
            library = Path(fields[5])
            if ".so" in library.name and ("Kratos" in library.name or library.name.startswith("task")):
                libraries.add(library)
    if not any(path.name == "libKratosCore.so" for path in libraries):
        raise RuntimeError("Kratos Core is absent from the process map")
    mappings = {}
    for library in sorted(libraries):
        with library.open("rb") as file:
            fingerprint = hashlib.file_digest(file, "sha256").hexdigest()
        mappings[library.name] = {"path": str(library), "sha256": fingerprint}
    print(f"Recorded {len(mappings)} mapped Kratos and observer libraries")
    write(path, mappings)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
