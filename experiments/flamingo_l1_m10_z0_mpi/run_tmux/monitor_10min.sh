#!/usr/bin/env bash
set -u

run_dir=/data1/gushengda/cosweb/experiments/flamingo_l1_m10_z0_mpi/run_tmux
monitor_log="$run_dir/progress_10min.log"

while true; do
  timestamp=$(date -u +'%FT%TZ')
  status=$(tr '\n' ' ' < "$run_dir/RUN_STATUS" 2>/dev/null || printf 'UNKNOWN')
  if [[ -s "$run_dir/timesteps.txt" ]]; then
    latest=$(tail -n 1 "$run_dir/timesteps.txt")
    step=$(awk '{print $1}' <<< "$latest")
    scale_factor=$(awk '{print $3}' <<< "$latest")
    redshift=$(awk '{print $4}' <<< "$latest")
  else
    step=NA
    scale_factor=NA
    redshift=NA
  fi
  snapshots=$(find "$run_dir" -maxdepth 1 -type d -name 'flamingo_[0-9][0-9][0-9][0-9]' -printf '%f,' | sort | tr -d '\n')
  printf '%s status="%s" step=%s a=%s z=%s snapshots=%s\n' \
    "$timestamp" "$status" "$step" "$scale_factor" "$redshift" "${snapshots:-none}" >> "$monitor_log"

  case "$status" in
    COMPLETED*|FAILED*) exit 0 ;;
  esac
  sleep 600
done
