#!/usr/bin/env bash
set -euo pipefail

ROOT=/data1/gushengda/cosweb
EXPERIMENT="$ROOT/experiments/ede_topology_preregistered"
BINARY="$ROOT/build/monofonIC-axiclass-local/monofonIC"
export PATH="$ROOT/envs/flamingo-build/bin:$PATH"
export LD_LIBRARY_PATH="$ROOT/envs/flamingo-build/lib:$ROOT/envs/flamingo-build/lib64"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-28}"

if [[ "$#" -lt 2 ]]; then
  echo "usage: $0 MODEL SEED [SEED ...]" >&2
  exit 2
fi

model=$1
shift
for seed in "$@"; do
  config="$EXPERIMENT/config/science/generated/$model/$seed/monofonic.conf"
  output="$EXPERIMENT/runs/science/$model/$seed/initial_conditions.hdf5"
  log="$EXPERIMENT/runs/science/$model/$seed/monofonic.log"
  if [[ -s "$output" ]]; then
    echo "$model/$seed: IC exists, skipping"
    continue
  fi
  echo "$model/$seed: generating IC"
  "$BINARY" "$config" > "$log" 2>&1
done
