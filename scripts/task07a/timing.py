"""Run the qualified native probe in three separate pinned processes."""

import argparse
from collections import defaultdict
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import statistics
import subprocess


def command(*args):
    return subprocess.check_output(args, text=True)


def verify_fused_path(core, output):
    symbols = command("nm", "-D", core)
    symbol = next(line.split()[-1] for line in symbols.splitlines()
                  if "PlaneStressJ2Projected5DLaw" in line and "CalculateMaterialResponseCauchy" in line)
    raw = command("objdump", "-d", "--no-show-raw-insn", f"--disassemble={symbol}", core)
    disassembled = subprocess.run(["c++filt"], input=raw, text=True, capture_output=True, check=True).stdout
    instructions = {
        int(address, 16): (opcode, operand)
        for address, opcode, operand in re.findall(
            r"^\s*([0-9a-f]+):[ \t]+(\S+)[ \t]*(.*)$", disassembled, re.M
        )
    }
    addresses = sorted(instructions)
    following = dict(zip(addresses[:-1], addresses[1:], strict=True))
    calls = {address for address, (opcode, operand) in instructions.items()
             if opcode.startswith("call") and "PlaneStressJ2Projected5DLaw::Integrate" in operand}
    # The compiler can duplicate the call on mutually exclusive flag paths.
    # Walk both successors of every conditional branch in the compiled entry.
    pending = [(addresses[0], 0)]
    seen = set()
    reached = set()
    maximum = 0
    while pending:
        address, count = pending.pop()
        if address not in instructions or (address, count) in seen:
            continue
        seen.add((address, count))
        opcode, operand = instructions[address]
        if address in calls:
            count += 1
            reached.add(address)
        maximum = max(maximum, count)
        if maximum > 1:
            raise RuntimeError("The compiled response has a path with repeated integration")
        if opcode.startswith("j"):
            target = re.match(r"[0-9a-f]+", operand)
            if target:
                pending.append((int(target[0], 16), count))
        if not opcode.startswith(("jmp", "ret")) and address in following:
            pending.append((following[address], count))
    if maximum != 1 or reached != calls:
        raise RuntimeError(f"Unable to account for every compiled response integration call: {calls}, {reached}")
    output.write_text(disassembled + f"\nCall locations: {sorted(hex(i) for i in calls)}\n"
                      f"Maximum integration calls along a compiled response path: {maximum}\n", encoding="utf-8")


def write_rows(path, rows):
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    out = args.out
    with (out / "response_contract_checks.csv").open(newline="", encoding="utf-8") as file:
        contracts = list(csv.DictReader(file))
    if json.loads((out / "summary.json").read_text())["status"] != "PASS" or not contracts or any(
        row["status"] != "PASS" for row in contracts
    ):
        raise RuntimeError("Run and pass material-point qualification before timing")
    stage = Path(os.environ["TASK07A_STAGE"])
    probe = stage / "task07a_native_probe"
    core = stage / "libKratosShellConstitutiveLawsCore.so"
    props = (core, probe, Path(os.environ["KRATOS_INSTALL"]) / "libs/libKratosCore.so")
    cpu = min(os.sched_getaffinity(0))
    verify_fused_path(core, out / "fused_integration_disassembly.log")
    rows = []
    with (out / "native_timing.log").open("w", encoding="utf-8") as log:
        log.write(f"CPU affinity: {cpu}\n")
        for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "LD_PRELOAD"):
            log.write(f"{key}={os.environ.get(key, '')}\n")
        for path in props:
            log.write(f"{hashlib.sha256(path.read_bytes()).hexdigest()}  {path}\n")
        log.write(command("ldd", probe))
        for i in range(3):
            output = stage / f"timing_run_{i}.csv"
            args = ["taskset", "-c", str(cpu), probe, "timing", output, str(i)]
            log.write("$ " + " ".join(map(str, args)) + "\n")
            log.flush()
            subprocess.run(args, stdout=log, stderr=subprocess.STDOUT, check=True)
            with output.open(newline="", encoding="utf-8") as file:
                rows.extend(csv.DictReader(file))
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["law"], row["workload"], row["operation"]].append(float(row["ns_per_call"]))
    summary = []
    for (law, workload, operation), values in sorted(grouped.items()):
        assert len(values) == 21
        median = statistics.median(values)
        summary.append(dict(law=law, workload=workload, operation=operation, repetitions=len(values),
                            median_ns=median, mad_ns=statistics.median(abs(x - median) for x in values),
                            min_ns=min(values), max_ns=max(values)))
    assert len(summary) == 27
    write_rows(out / "native_timing_raw.csv", rows)
    write_rows(out / "native_timing_summary.csv", summary)


if __name__ == "__main__":
    main()
