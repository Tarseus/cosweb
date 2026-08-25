#!/usr/bin/env bash
set -u

experiment_dir=/data1/gushengda/cosweb/experiments/flamingo_l1_m10_z0_mpi
run_dir="$experiment_dir/run_tmux"
swift_bin=/data1/gushengda/cosweb/build/flamingo/swift_mpi
flamingo_prefix=/data1/gushengda/cosweb/envs/flamingo-build
status_file="$run_dir/RUN_STATUS"

cd "$run_dir" || exit 1
printf 'RUNNING start_utc=%s pid=%s\n' "$(date -u +'%FT%TZ')" "$$" > "$status_file"

export PATH="$flamingo_prefix/bin:$PATH"
export LD_LIBRARY_PATH="$flamingo_prefix/lib:$flamingo_prefix/lib64:${LD_LIBRARY_PATH:-}"
export OMP_NUM_THREADS=28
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
  -P Snapshots:output_list:../output_list_z0.txt \
  -P PowerSpectrum:output_list:../output_list_ps_z0.txt \
  -P Restarts:onexit:0 \
  -P Restarts:delta_hours:100 \
  -P Restarts:max_run_time:100 \
  -P Restarts:resubmit_on_exit:0 \
  flamingo.yml
exit_code=$?

if [[ $exit_code -eq 0 ]]; then
  state=COMPLETED
else
  state=FAILED
fi
printf '%s end_utc=%s exit_code=%s\n' "$state" "$(date -u +'%FT%TZ')" "$exit_code" > "$status_file"
exit "$exit_code"
