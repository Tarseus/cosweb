#!/usr/bin/env bash
set -u

here=/data1/gushengda/cosweb/experiments/flamingo_memory_ab
while true; do
  timestamp=$(date -u +'%FT%TZ')
  suite=$(tr '\n' ' ' < "$here/SUITE_STATUS" 2>/dev/null || printf UNKNOWN)
  for variant in arena_slots200 arena_slots64; do
    run_dir="$here/$variant"
    if [[ -s "$run_dir/timesteps.txt" ]]; then
      line=$(tail -n 1 "$run_dir/timesteps.txt")
      step=$(awk '{print $1}' <<< "$line")
      redshift=$(awk '{print $4}' <<< "$line")
    else
      step=NA
      redshift=NA
    fi
    printf '%s suite="%s" variant=%s step=%s z=%s\n' \
      "$timestamp" "$suite" "$variant" "$step" "$redshift" >> "$here/progress_10min.log"
  done
  case "$suite" in
    COMPLETED*|FAILED*) exit 0 ;;
  esac
  sleep 600
done
