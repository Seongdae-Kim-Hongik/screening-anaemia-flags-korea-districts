#!/bin/bash
# Part of the public analysis code for anaemia flags from national health screening in Korean districts, 2011-2024 (MIT licence). Inputs are read from environment variables; see README.md.
N=${SK_RSLOTS:-1}; D=${TMPDIR:-.}/rslots; mkdir -p "$D"
while :; do
  while [ "$(pgrep -f 'bin/exec/R --no-echo' | wc -l | tr -d ' ')" -ge 12 ]; do sleep 60; done
  for i in $(seq 1 "$N"); do
    if mkdir "$D/s$i" 2>/dev/null; then
      echo $$ > "$D/s$i/pid"; trap 'rm -rf "$D/s'$i'"' EXIT INT TERM
      nice -n 10 "$@"; exit $?
    fi
    p=$(cat "$D/s$i/pid" 2>/dev/null); [ -n "$p" ] && ! kill -0 "$p" 2>/dev/null && rm -rf "$D/s$i"
  done
  sleep 5
done
