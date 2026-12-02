"""Verify the runtime installation and preserve the source checkout status."""
import json
import os
import platform
import subprocess
import sys
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo

from kratos_section import env_record


def command(*args):
    return subprocess.check_output(args, text=True).strip()


def main(out):
    source = os.environ["KRATOS_SOURCE"]
    install = Path(os.environ["KRATOS_INSTALL"])
    baseline = json.loads(Path("results/modern_shell_integration/metadata.json").read_text(encoding="utf-8"))
    record = env_record()
    revision = command("git", "-C", source, "rev-parse", "HEAD")
    cache = (install.parent / "build/CMakeCache.txt").read_text().splitlines()
    assert revision == baseline["kratos_pin"] == record["kratos_pin"]
    assert record["lib_sha256"] == baseline["lib_sha256"]
    assert "CMAKE_BUILD_TYPE:STRING=Release" in cache
    symbol = "Kratos::PlaneStressJ2ProjectedLaw::CalculateMaterialResponsePK2("
    core = install / "libs/libKratosShellConstitutiveLawsCore.so"
    symbols = [line for line in command("nm", "-DC", str(core)).splitlines() if symbol in line]
    assert len(symbols) == 1
    maps = Path("/proc/self/maps").read_text().splitlines()
    loaded = sorted({line.split()[-1] for line in maps if str(core) in line})
    assert loaded == [str(core.resolve())]
    status = command("git", "-C", source, "status", "--short", "--branch")
    (out / "kratos_source_status.txt").write_text(status + "\n", encoding="utf-8")
    record.update(task="06a.1 modern shell verification coverage closure",
                  kratos_source=source, kratos_source_revision=revision, build_type="Release",
                  compiler=command("g++-13", "--version").splitlines()[0],
                  python_executable=sys.executable, architecture=platform.machine(),
                  execution_time=datetime.now(ZoneInfo("Europe/Berlin")).isoformat(timespec="seconds"),
                  optimized_projected_law_loaded=True, loaded_fused_library=loaded[0], fused_symbol=symbols[0],
                  hashes_equal_task06a=True, source_checkout_status=status.splitlines(),
                  workspace_revision=command("git", "rev-parse", "HEAD"), working_directory=str(Path.cwd()))
    (out / "metadata.json").write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    print("Release libraries match Task 06a; optimized fused override is loaded")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
