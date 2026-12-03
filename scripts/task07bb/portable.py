"""Seal closed evidence files, export them locally, and verify an extraction."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile

MANIFEST = "portable_manifest.json"
OPTIONAL = "regenerable_manifest.json"
ENVELOPES = {MANIFEST, OPTIONAL, "logs/package.log", "logs/manifest_verification.log"}
TEXT_SUFFIXES = {".csv", ".json", ".log", ".md", ".mdpa", ".patch", ".py", ".sh", ".svg", ".txt"}


def digests(path):
    data = path.read_bytes()
    result = {"raw_sha256": hashlib.sha256(data).hexdigest(), "bytes": len(data)}
    if path.suffix in TEXT_SUFFIXES and b"\x00" not in data:
        try:
            data.decode("utf-8")
        except UnicodeDecodeError:
            return result
        canonical = data.replace(b"\r\n", b"\n").replace(b"\r", b"\n")
        result["canonical_lf_sha256"] = hashlib.sha256(canonical).hexdigest()
    return result


def write(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n",
                    encoding="utf-8", newline="\n")


def seal(root):
    required = {}
    optional = {}
    for path in sorted(root.rglob("*")):
        name = path.relative_to(root).as_posix()
        if path.is_file() and name not in ENVELOPES:
            target = optional if name.startswith("regenerable/") else required
            target[name] = digests(path)
    if not required:
        raise ValueError(f"No required evidence in {root}")
    for manifest, files in ((MANIFEST, required), (OPTIONAL, optional)):
        write(root / manifest, {"files": files, "count": len(files)})
    return len(required)


def manifest_files(root, manifest):
    data = json.loads((root / manifest).read_text(encoding="utf-8"))
    if data["count"] != len(data["files"]):
        raise ValueError(f"Inconsistent count in {manifest}")
    for name in data["files"]:
        path = Path(name)
        if (path.is_absolute() or "\\" in name or ".." in path.parts or
                path.as_posix() != name or name in ENVELOPES):
            raise ValueError(f"Invalid evidence path {name!r}")
    return data["files"]


def verify(root, allow_line_endings=False):
    files = manifest_files(root, MANIFEST)
    optional = manifest_files(root, OPTIONAL)
    if files.keys() & optional.keys():
        raise ValueError("Required and optional evidence overlap")
    for name, expected in files.items():
        actual = digests(root / name)
        if actual == expected:
            continue
        canon = expected.get("canonical_lf_sha256")
        if not (allow_line_endings and canon and actual.get("canonical_lf_sha256") == canon):
            raise ValueError(f"Evidence hash mismatch: {name}")
    return len(files)


def export(root, archive, repository):
    names = set(manifest_files(root, MANIFEST)) | {MANIFEST, OPTIONAL}
    if repository:
        prefix = root.relative_to(repository)
        paths = {(prefix / name).as_posix() for name in names}
        eligible = subprocess.check_output(
            ["git", "-C", str(repository), "ls-files", "-z", "--cached", "--others",
             "--exclude-standard", "--", prefix.as_posix()]).decode("utf-8")
        missing = paths - set(eligible.split("\0"))
        if missing:
            raise ValueError(f"Required evidence excluded from working-tree export: {sorted(missing)}")
        names |= {name for name in ENVELOPES - {MANIFEST, OPTIONAL} if (root / name).is_file()
                  and name != "logs/manifest_verification.log"}
    with ZipFile(archive, "w", ZIP_DEFLATED) as output:
        for name in sorted(names):
            output.write(root / name, name)
    with TemporaryDirectory(prefix="kratos-evidence-", dir=archive.parent) as temp:
        with ZipFile(archive) as output:
            if output.testzip() is not None:
                raise ValueError("ZIP CRC check failed")
            output.extractall(temp)
        count = verify(Path(temp))
        print(f"Verified {count} portable files by raw and applicable LF SHA-256 in {temp}")
    print(f"Local archive {archive}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("seal", "verify", "export"))
    parser.add_argument("root", type=Path)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--repository", type=Path)
    parser.add_argument("--allow-line-endings", action="store_true")
    args = parser.parse_args()
    root = args.root.resolve()
    if args.action == "seal":
        print(f"Sealed {seal(root)} required files")
    elif args.action == "verify":
        print(f"Verified {verify(root, args.allow_line_endings)} required files")
    else:
        if args.archive is None:
            parser.error("--archive is required for export")
        export(root, args.archive.resolve(), args.repository.resolve() if args.repository else None)


if __name__ == "__main__":
    main()
