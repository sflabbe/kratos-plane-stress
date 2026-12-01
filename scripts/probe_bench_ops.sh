#!/bin/bash
cd /home/sebastian/task03a-kratos-v10.4.3/kratos-plane-stress
export LD_LIBRARY_PATH=$PWD/.build/install/libs
for law in stock j2 projected; do
for op in stress tangent combined finalize finalize_repeat increment empty; do
  taskset -c 4 env OMP_NUM_THREADS=1 .build/constitutive_benchmark \
    --workload-dir results/constitutive_performance/workloads \
    --laws "$law" --ops "$op" --reps 1 --batches 2 \
    --out "/tmp/t_${law}_${op}.csv" > "/tmp/t_${law}_${op}.log" 2>&1
  echo "$law $op exit=$? rows=$(wc -l < /tmp/t_${law}_${op}.csv 2>/dev/null)"
done
done
