#!/usr/bin/env bash
set -euo pipefail
bash scripts/task07ba/build_probe.sh "$1/element_probe_build.log"
bash scripts/task07ba/run_campaign.sh elements "$1"
