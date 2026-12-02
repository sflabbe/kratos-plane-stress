#!/usr/bin/env bash
# grep helper inside WSL. usage: grep_kratos.sh <pattern> <dir>
set -uo pipefail
K=/home/sebastian/task03a-kratos-v10.4.3/Kratos
grep -rn "$1" "${2:-$K}" 2>/dev/null | head -20
