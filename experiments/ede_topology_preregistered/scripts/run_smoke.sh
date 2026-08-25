#!/usr/bin/env bash
set -euo pipefail

ROOT=/data1/gushengda/cosweb
EXPERIMENT="$ROOT/experiments/ede_topology_preregistered"
BINARY="$ROOT/build/monofonIC-axiclass-local/monofonIC"
export PATH="$ROOT/envs/flamingo-build/bin:$PATH"
export LD_LIBRARY_PATH="$ROOT/envs/flamingo-build/lib:$ROOT/envs/flamingo-build/lib64"
export OMP_NUM_THREADS=16

mkdir -p "$EXPERIMENT/runs/smoke" "$EXPERIMENT/logs"
for model in lcdm ede shifted_lcdm; do
  "$BINARY" "$EXPERIMENT/config/$model/smoke.conf" \
    > "$EXPERIMENT/logs/${model}_smoke.log" 2>&1
done

python "$EXPERIMENT/scripts/validate_smoke_ics.py"

