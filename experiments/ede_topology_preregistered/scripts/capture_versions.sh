#!/usr/bin/env bash
set -euo pipefail

ROOT=/data1/gushengda/cosweb
EXPERIMENT="$ROOT/experiments/ede_topology_preregistered"
OUT="$EXPERIMENT/runs/version_capture"
mkdir -p "$OUT"

git -C "$ROOT/repositories/SWIFT" rev-parse HEAD > "$OUT/swift_commit.txt"
git -C "$ROOT/repositories/monofonIC" rev-parse HEAD > "$OUT/monofonic_commit.txt"
git -C "$ROOT/repositories/AxiCLASS" rev-parse HEAD > "$OUT/axiclass_commit.txt"
git -C "$ROOT/repositories/monofonIC" diff -- \
  external/class.cmake include/grid_ghosts.hh include/HDF_IO.hh \
  src/ic_generator.cc src/plugins/transfer_CLASS.cc \
  > "$OUT/monofonic_local.patch"
adapter_status=0
git -C "$ROOT/build/AxiCLASS-monofonIC" diff --no-index /dev/null CMakeLists.txt \
  > "$OUT/axiclass_build_adapter.patch" || adapter_status=$?
if [[ "$adapter_status" -ne 1 ]]; then
  exit "$adapter_status"
fi
sha256sum "$EXPERIMENT/PREREGISTRATION.md" > "$OUT/preregistration.sha256"
