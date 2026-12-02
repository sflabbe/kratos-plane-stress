#!/usr/bin/env bash
# Task 05b — response-contract and regression test runner for ONE
# implementation. Run inside Debian WSL2:
#   wsl bash scripts/run_task05b_tests.sh <impl> <install-dir> <probe-binary>
#   <impl> = baseline | optimized
# Logs to results/constitutive_optimization/<impl>/test_<impl>.log and writes
#   responses_<impl>.csv        deterministic combined-response dump (all laws)
#   initial_state_<impl>.csv    native initial-state probe dump (projected law)
#   examples_<impl>/            canonical projected-law shell example outputs
set -uo pipefail
REPO=/home/sebastian/task03a-kratos-v10.4.3/kratos-plane-stress
cd "$REPO"
IMPL="$1"; INST="$2"; PROBE="$3"
RES=results/constitutive_optimization/$IMPL
mkdir -p "$RES"
export PYTHONPATH="$INST:$INST/libs:$REPO"
export LD_LIBRARY_PATH="$INST/libs"
export OMP_NUM_THREADS=1 PYTHONNOUSERSITE=1
unset LD_PRELOAD
LOG="$RES/test_${IMPL}.log"
{
  echo "=== Task 05b test battery: $IMPL $(date -u +%FT%TZ) ==="
  echo "install: $INST"
  sha256sum "$INST"/libs/libKratosShellConstitutiveLawsCore.so "$INST"/libs/KratosShellConstitutiveLawsApplication.cpython-313-x86_64-linux-gnu.so
  if nm -DC "$INST/libs/libKratosShellConstitutiveLawsCore.so" | grep "PlaneStressJ2ProjectedLaw::CalculateMaterialResponsePK2"; then
    echo "fused override symbol: PRESENT"
  else
    echo "fused override symbol: ABSENT (baseline)"
  fi
  echo
  echo '$ python3 -u scripts/check_native_install.py '"$INST"
  python3 -u scripts/check_native_install.py "$INST" || echo "check_native_install_exit=$?"
  echo
  echo '$ python3 -u -m unittest -v tests.test_projected_combined_response tests.test_projected_task05b_contracts'
  rc=0
  python3 -u -m unittest -v tests.test_projected_combined_response tests.test_projected_task05b_contracts || rc=$?
  echo "task05b_contract_tests_exit=$rc"
  echo
  echo '$ python3 -u -m unittest -v tests.test_native tests.test_canonical_native tests.test_reference tests.test_canonical_inputs'
  rc2=0
  python3 -u -m unittest -v tests.test_native tests.test_canonical_native tests.test_reference tests.test_canonical_inputs || rc2=$?
  echo "native_regression_exit=$rc2"
  echo
  echo '$ python3 -u -m unittest -v tests.test_projected_qualification tests.test_projected_coverage_closure tests.test_scientific_qualification'
  rc3=0
  python3 -u -m unittest -v tests.test_projected_qualification tests.test_projected_coverage_closure tests.test_scientific_qualification || rc3=$?
  echo "qualification_regression_exit=$rc3"
  echo
  echo '$ python3 -u scripts/task05b_dump_responses.py --laws projected,j2 --out '"$RES/responses_${IMPL}.csv"
  python3 -u scripts/task05b_dump_responses.py --laws projected,j2 --out "$RES/responses_${IMPL}.csv"
  echo "dump_exit=$?"
  echo
  echo "\$ $PROBE --out $RES/initial_state_${IMPL}.csv"
  "$PROBE" --out "$RES/initial_state_${IMPL}.csv"
  echo "probe_exit=$?"
  echo
  echo '--- canonical projected-law shell examples (MainKratos.py) ---'
  for ex in j2_projected_shell_patch j2_projected_mitc4_patch; do
    d="$RES/examples_${IMPL}/$ex"
    rm -rf "$d"; mkdir -p "$d"
    cp "$REPO/examples/structural_mechanics/validation/$ex/source/"* "$d/"
    (cd "$d" && python3 -u MainKratos.py > run.log 2>&1)
    echo "$ex exit=$? vtk_files=$(ls "$d" | grep -ci vtk || true)"
    tail -3 "$d/run.log"
  done
  echo "=== done $IMPL ==="
} > "$LOG" 2>&1
echo "wrote $LOG"
grep -E "_exit=|OK|FAILED|Ran " "$LOG" | head -20
