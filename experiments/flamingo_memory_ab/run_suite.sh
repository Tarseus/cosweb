#!/usr/bin/env bash
set -u

here=/data1/gushengda/cosweb/experiments/flamingo_memory_ab
printf 'RUNNING start_utc=%s current=arena_slots200\n' "$(date -u +'%FT%TZ')" > "$here/SUITE_STATUS"
"$here/run_variant.sh" "$here/arena_slots200" 200
first_exit=$?

if [[ $first_exit -ne 0 ]]; then
  printf 'FAILED end_utc=%s variant=arena_slots200 exit_code=%s\n' \
    "$(date -u +'%FT%TZ')" "$first_exit" > "$here/SUITE_STATUS"
  exit "$first_exit"
fi

printf 'RUNNING update_utc=%s current=arena_slots64\n' "$(date -u +'%FT%TZ')" > "$here/SUITE_STATUS"
"$here/run_variant.sh" "$here/arena_slots64" 64
second_exit=$?

if [[ $second_exit -eq 0 ]]; then
  state=COMPLETED
else
  state=FAILED
fi
printf '%s end_utc=%s variant=arena_slots64 exit_code=%s\n' \
  "$state" "$(date -u +'%FT%TZ')" "$second_exit" > "$here/SUITE_STATUS"
exit "$second_exit"
