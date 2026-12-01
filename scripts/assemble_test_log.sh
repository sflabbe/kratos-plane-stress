#!/bin/bash
# Assemble results/constitutive_performance/test.log (run in WSL repo).
cd /home/sebastian/task03a-kratos-v10.4.3/kratos-plane-stress/results/constitutive_performance
{
  echo '=== Task 05 constitutive benchmark test.log ==='
  echo "date: $(date -u +%FT%TZ)"
  echo
  echo '--- build.log (tail) ---'; tail -3 build.log
  for r in 1 2 3; do echo "--- run$r.log (tail) ---"; tail -2 "run$r.log"; done
  echo '--- verify.log (tail) ---'; tail -2 verify.log
  echo '--- refinement.log (tail) ---'; tail -2 refinement.log
  echo '--- analyzer (key output) ---'; grep -A20 'summary written' /tmp/analyze5.log | head -22
  echo '--- python interface run ---'; grep -i 'wrote' python_interface_run.log
  echo '--- constitutive regressions: results/scientific_qualification/test.log ---'
  grep -E 'task03b_regression_exit|coverage_closure_exit|scientific_qualification_exit|^(OK|FAILED)|^Ran ' ../scientific_qualification/test.log
} > test.log
wc -l test.log
