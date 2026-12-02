#!/usr/bin/env bash
# Task 06a preflight — Task 05b initial-state probe rerun (successful rerun evidence set).
# Run inside Debian WSL2:
#   wsl -d Debian -- bash /mnt/c/Users/sflab/kratos-plane-stress/scripts/task06a/preflight_probes.sh
# Writes into /mnt/c/Users/sflab/kratos-plane-stress/results/constitutive_optimization/preflight_rerun/
set -uo pipefail
W=/mnt/c/Users/sflab/kratos-plane-stress
REPO=/home/sebastian/task03a-kratos-v10.4.3/kratos-plane-stress
RES="$W/results/constitutive_optimization/preflight_rerun"
mkdir -p "$RES"
{
  echo "=== Task 06a preflight: Task 05b initial-state probe rerun ==="
  echo "date_utc: $(date -u +%Y-%m-%dT%H:%M:%SZ)"
  echo "host: $(uname -a)"
  echo "python: $(python3 --version 2>&1)"
  echo "compiler: $(g++-13 --version | head -1)"
} > "$RES/probe_rerun.log"

for impl in baseline optimized; do
  case $impl in
    baseline) INST="$REPO/.build/install-task05b-baseline"; PROBE="$REPO/.build/task05b_probe_baseline";;
    optimized) INST="$REPO/.build/install"; PROBE="$REPO/.build/task05b_probe_optimized";;
  esac
  echo "--- $impl ---" >> "$RES/probe_rerun.log"
  echo "probe_exe: $PROBE" >> "$RES/probe_rerun.log"
  echo "probe_sha256: $(sha256sum "$PROBE" | cut -d' ' -f1)" >> "$RES/probe_rerun.log"
  echo "install: $INST" >> "$RES/probe_rerun.log"
  for lib in libKratosShellConstitutiveLawsCore.so libKratosConstitutiveLawsCore.so libKratosCore.so; do
    echo "lib_sha256 $lib: $(sha256sum "$INST/libs/$lib" | cut -d' ' -f1)" >> "$RES/probe_rerun.log"
  done
  {
    echo "--- $impl ldd (loaded libraries at runtime) ---"
    LD_LIBRARY_PATH="$INST/libs" ldd "$PROBE" | grep -i kratos
  } >> "$RES/probe_rerun.log"
  rm -f "$RES/initial_state_${impl}.csv"
  ( cd "$RES" && LD_LIBRARY_PATH="$INST/libs" OMP_NUM_THREADS=1 "$PROBE" --out "$RES/initial_state_${impl}.csv" ) > "$RES/probe_${impl}.log" 2>&1
  ec=$?
  echo "$impl probe_exit=$ec rows=$(wc -l < "$RES/initial_state_${impl}.csv" 2>/dev/null || echo 0) csv_sha256=$(sha256sum "$RES/initial_state_${impl}.csv" 2>/dev/null | cut -d' ' -f1)" >> "$RES/probe_rerun.log"
  echo "$impl probe_exit=$ec"
done

# numerical baseline-vs-optimized comparison
if [ -f "$RES/initial_state_baseline.csv" ] && [ -f "$RES/initial_state_optimized.csv" ]; then
  python3 - "$RES" <<'PYEOF' >> "$RES/probe_rerun.log" 2>&1
import csv, sys, hashlib
res = sys.argv[1]
def load(p):
    with open(p) as f:
        r = list(csv.reader(f))
    return r[0], r[1:]
h0, rows0 = load(f"{res}/initial_state_baseline.csv")
h1, rows1 = load(f"{res}/initial_state_optimized.csv")
print("header_identical:", h0 == h1)
print("rows_baseline:", len(rows0), "rows_optimized:", len(rows1))
assert len(rows0) == len(rows1) and h0 == h1, "shape mismatch"
worst = 0.0; worst_key = None
nnum = 0
for r0, r1 in zip(rows0, rows1):
    assert r0[0] == r1[0]
    for k, a, b in zip(h0, r0, r1):
        try:
            fa, fb = float(a), float(b)
        except ValueError:
            if a != b:
                print("NONNUMERIC_DIFF", r0[0], k, a, b)
            continue
        nnum += 1
        d = abs(fa - fb)
        if d > worst:
            worst, worst_key = d, (r0[0], k)
print("numeric_cells_compared:", nnum)
print("max_abs_diff:", worst, "at", worst_key)
print("byte_identical:", open(f"{res}/initial_state_baseline.csv","rb").read() == open(f"{res}/initial_state_optimized.csv","rb").read())
PYEOF
fi
echo "wrote $RES"
