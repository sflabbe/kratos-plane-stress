#!/usr/bin/env bash
# Task 05b — one native benchmark process run + untimed verify pass for one
# implementation. Run inside Debian WSL2:
#   wsl bash scripts/run_optimization_bench_05b.sh <impl> <install-dir> <bench-binary> <run-id>
#   <impl> = baseline | optimized   <run-id> = run1 | run2 | run3
# Writes into results/constitutive_optimization/<impl>/ :
#   timing_<run-id>.csv, timing_raw.csv (appended), verify.csv (first run),
#   run_<run-id>.log (stdout/stderr incl. loaded-library paths and hashes)
# Pinning: single core (taskset -c 4), OMP_NUM_THREADS=1, no LD_PRELOAD.
set -uo pipefail
REPO=/home/sebastian/task03a-kratos-v10.4.3/kratos-plane-stress
IMPL="$1"; INST="$2"; BENCH="$3"; RUN="$4"
cd "$REPO"
RES=results/constitutive_optimization/$IMPL
mkdir -p "$RES"
WL=results/constitutive_performance/workloads
LOG="$RES/run_${RUN}.log"
PROV="$RES/provenance_${RUN}.txt"
{
  echo "=== Task 05b $IMPL $RUN $(date -u +%FT%TZ) ==="
  echo "bench binary: $BENCH"; sha256sum "$BENCH"
  echo "install libs dir: $INST/libs"; sha256sum "$INST"/libs/*.so | sort -k2
  echo "symbol check (fused override):"
  if nm -DC "$INST/libs/libKratosShellConstitutiveLawsCore.so" | grep -q "PlaneStressJ2ProjectedLaw::CalculateMaterialResponsePK2"; then
    echo "  PlaneStressJ2ProjectedLaw::CalculateMaterialResponsePK2 PRESENT"
  else
    echo "  PlaneStressJ2ProjectedLaw::CalculateMaterialResponsePK2 ABSENT (baseline)"
  fi
} > "$PROV" 2>&1
taskset -c 4 env OMP_NUM_THREADS=1 LD_LIBRARY_PATH="$INST/libs" "$BENCH" \
    --workload-dir "$WL" \
    --laws stock,j2,projected \
    --ops stress,tangent,combined,finalize,finalize_repeat,finalize_after_trial,increment,empty,clock \
    --reps 7 --batches 30 \
    --out "$RES/timing_${RUN}.csv" > "$LOG" 2>&1
echo "timing $RUN exit=$?" >> "$LOG"
{
  echo "loaded ShellConstitutiveLaws libs seen by the timing process:"
  grep "loaded-lib" "$LOG" | grep -i shellconstitutive || true
} >> "$PROV"
taskset -c 4 env OMP_NUM_THREADS=1 LD_LIBRARY_PATH="$INST/libs" "$BENCH" \
    --workload-dir "$WL" \
    --laws stock,j2,projected --ops stress --reps 1 --batches 1 \
    --out /dev/null \
    --verify "$RES/verify_${RUN}.csv" > "$RES/verify_${RUN}.log" 2>&1
echo "verify $RUN exit=$?" >> "$LOG"
cat "$PROV" >> "$LOG"
# Append to the concatenated raw file (header once).
if [ ! -f "$RES/timing_raw.csv" ]; then
  head -1 "$RES/timing_${RUN}.csv" | sed 's/$/,process_run/' > "$RES/timing_raw.csv"
fi
tail -n +2 "$RES/timing_${RUN}.csv" | sed "s/$/,$RUN/" >> "$RES/timing_raw.csv"
wc -l "$RES/timing_${RUN}.csv" "$RES/verify_${RUN}.csv" >> "$LOG"
echo "done $IMPL $RUN"
