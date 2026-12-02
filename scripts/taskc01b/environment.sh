#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../task06a1/environment.sh"
export CONTACT_ENV="${1:?select S or G}"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
root="$(dirname "$KRATOS_SOURCE")"
export C01B_STOCK_LIBS="${C01B_STOCK_LIBS:-$root/g01b/stock}"
export C01B_AB2="${C01B_AB2:-$root/g01d/AB2.so}"
export C01B_G01D_TEST="${C01B_G01D_TEST:-$root/g01d/AB2/kratos/tests/test_exact_integration.py}"
case "$CONTACT_ENV" in
    S) export LD_LIBRARY_PATH="$C01B_STOCK_LIBS:$LD_LIBRARY_PATH" ;;
    G) test -f "$C01B_AB2"; export LD_PRELOAD="$C01B_AB2" ;;
    *) exit 2 ;;
esac
shift
exec "$@"
