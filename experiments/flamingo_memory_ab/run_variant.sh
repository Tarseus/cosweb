#!/usr/bin/env bash
set -u

if [[ $# -ne 2 ]]; then
  echo "usage: $0 RUN_DIRECTORY EXTRA_PARTICLE_SLOTS" >&2
  exit 2
fi

run_dir=$1
extra_slots=$2
source_dir=/data1/gushengda/cosweb/repositories/SWIFT/examples/FLAMINGO/L1_m10
swift_bin=/data1/gushengda/cosweb/build/flamingo/swift_mpi
flamingo_prefix=/data1/gushengda/cosweb/envs/flamingo-build

mkdir -p "$run_dir"
for item in FLAMINGO_m10_ICs.hdf5 UV_dust1_CR1_G1_shield1.hdf5 X_Ray_tables_flamingo.hdf5 flamingo.yml photometry yieldtables; do
  if [[ ! -e "$run_dir/$item" ]]; then
    ln -s "$source_dir/$item" "$run_dir/$item"
  fi
done

cd "$run_dir" || exit 1
printf 'RUNNING start_utc=%s slots=%s\n' "$(date -u +'%FT%TZ')" "$extra_slots" > RUN_STATUS

export PATH="$flamingo_prefix/bin:$PATH"
export LD_LIBRARY_PATH="$flamingo_prefix/lib:$flamingo_prefix/lib64:${LD_LIBRARY_PATH:-}"
export OMP_NUM_THREADS=28
export MALLOC_ARENA_MAX=2
export MALLOC_TRIM_THRESHOLD_=131072
ulimit -v 67108864

/usr/bin/time -v mpirun \
  --mca pml ob1 \
  --mca btl self,vader \
  --map-by ppr:1:socket:PE=28 \
  --bind-to core \
  -np 4 \
  "$swift_bin" \
  --flamingo \
  --cosmology \
  --power \
  -t 28 \
  -v 0 \
  -P Snapshots:output_list:/data1/gushengda/cosweb/experiments/flamingo_l1_m10_z0_mpi/output_list_z0.txt \
  -P Snapshots:select_output:/data1/gushengda/cosweb/experiments/flamingo_l1_m10_z0_mpi/select_output.yml \
  -P PowerSpectrum:output_list:/data1/gushengda/cosweb/experiments/flamingo_l1_m10_z0_mpi/output_list_ps_z0.txt \
  -P Scheduler:cell_extra_sparts:"$extra_slots" \
  -P Scheduler:cell_extra_gparts:"$extra_slots" \
  -P Restarts:onexit:0 \
  -P Restarts:delta_hours:100 \
  -P Restarts:max_run_time:100 \
  -P Restarts:resubmit_on_exit:0 \
  flamingo.yml > run.log 2>&1
exit_code=$?

if [[ $exit_code -eq 0 ]]; then
  state=COMPLETED
else
  state=FAILED
fi
printf '%s end_utc=%s exit_code=%s slots=%s\n' \
  "$state" "$(date -u +'%FT%TZ')" "$exit_code" "$extra_slots" > RUN_STATUS
exit "$exit_code"
