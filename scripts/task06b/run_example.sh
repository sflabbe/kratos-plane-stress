#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "$0")/../task06a1/environment.sh"
cd "${1:?supply an example directory}"
for file in MainKratos.py BenchmarkSetup.py Benchmark.json ProjectParameters.json StructuralMaterials.json Mesh.mdpa; do
    test -f "$file"
done
exec python3 -u MainKratos.py
