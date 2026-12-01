#!/usr/bin/env bash
# Task 05 — build and run the native constitutive benchmark in Debian WSL2.
#   wsl bash scripts/run_constitutive_benchmark.sh
# Produces (under results/constitutive_performance/):
#   native_timing_raw.csv          one row per law/workload/op/rep/batch, 3 process runs concatenated
#   native_verify.csv              untimed verification pass (native stresses + law diagnostics)
#   native_refinement_raw.csv      uniaxial refinement timing/endpoint raw rows
#   build.log, run1.log, run2.log, run3.log, verify.log, refinement.log
# Pinning: single core (taskset -c 4), OMP_NUM_THREADS=1, same pinned libs for
# all laws. The benchmark process is the only timed workload on that core.
set -uo pipefail
REPO=/home/sebastian/task03a-kratos-v10.4.3/kratos-plane-stress
cd "$REPO"
bash scripts/build_constitutive_benchmark.sh > results/constitutive_performance/build.log 2>&1 || { echo build failed; exit 1; }
export LD_LIBRARY_PATH="$REPO/.build/install/libs"
RES=results/constitutive_performance
mkdir -p "$RES"
BENCH="$REPO/.build/constitutive_benchmark"
WL="$RES/workloads"
rm -f "$RES/native_timing_raw.csv" "$RES/native_verify.csv" "$RES/native_refinement_raw.csv"
for run in 1 2 3; do
    taskset -c 4 env OMP_NUM_THREADS=1 "$BENCH" \
        --workload-dir "$WL" \
        --laws stock,j2,projected \
        --ops stress,tangent,combined,finalize,finalize_repeat,increment,empty \
        --reps 7 --batches 30 \
        --out "$RES/native_timing_run$run.csv" > "$RES/run$run.log" 2>&1
    echo "run$run exit=$?"
done
head -1 "$RES/native_timing_run1.csv" | sed 's/$/,process_run/' > "$RES/native_timing_raw.csv"
for run in 1 2 3; do tail -n +2 "$RES/native_timing_run$run.csv" | sed "s/$/,run$run/" >> "$RES/native_timing_raw.csv"; done
taskset -c 4 env OMP_NUM_THREADS=1 "$BENCH" --workload-dir "$WL" \
    --laws stock,j2,projected --ops stress --reps 1 --batches 1 \
    --verify "$RES/native_verify.csv" > "$RES/verify.log" 2>&1
echo "verify exit=$?"
taskset -c 4 env OMP_NUM_THREADS=1 "$BENCH" --workload-dir "$WL" \
    --laws stock,j2,projected --ops empty --reps 1 --batches 1 \
    --refinements 1,2,4,8,16,32,64,128,256,1024 \
    --out /dev/null --out-refinement "$RES/native_refinement_raw.csv" > "$RES/refinement.log" 2>&1
echo "refinement exit=$?"
wc -l "$RES"/native_timing_raw.csv "$RES"/native_verify.csv "$RES"/native_refinement_raw.csv
