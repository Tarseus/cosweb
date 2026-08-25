#!/usr/bin/env bash
set -euo pipefail

if [[ "$#" -ne 2 ]]; then
  echo "usage: $0 MODEL SEED" >&2
  exit 2
fi

ROOT=/data1/gushengda/cosweb
EXPERIMENT="$ROOT/experiments/ede_topology_preregistered"
model=$1
seed=$2
run_dir="$EXPERIMENT/runs/science/$model/$seed"
config="$EXPERIMENT/config/science/generated/$model/$seed/swift.yml"
binary="$ROOT/build/constrained-dmo/swift"
export LD_LIBRARY_PATH="$ROOT/envs/flamingo-build/lib:$ROOT/envs/flamingo-build/lib64"
threads="${SWIFT_THREADS:-28}"

cd "$run_dir"
/usr/bin/time -v "$binary" -c -G -t "$threads" "$config" > swift.log 2>&1
