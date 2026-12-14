#!/bin/bash
# DREAMPlace (CPU build, Dockerfile.dreamplace) on ISPD 2015 designs:
#   docker build -t dreamplace-cpu:4adf954 -f scripts/oss/Dockerfile.dreamplace scripts/oss
#   scripts/oss/run_dp.sh <benchmark dir> <out dir> <threads> [designs...]
# The placed DEF is <out dir>/<design>/design/design.gp.def.
IMG=${DP_IMAGE:-dreamplace-cpu:4adf954}
HERE=$(cd "$(dirname "$0")" && pwd)
B=$(cd "$1" && pwd); mkdir -p "$2"; O=$(cd "$2" && pwd); T=$3; shift 3
ds=${*:-$(ls "$B" | grep mgc_ | grep -v superblue)}
for d in $ds; do
  lim=$(tr -d '\r' < "$B/$d/placement.constraints" | grep -o "[0-9.]*")
  den=$(awk -v l="$lim" 'BEGIN{printf "%.3f", l/100}')
  docker run --rm -v "$B:/b:ro" -v "$O:/o" -v "$HERE:/s:ro" "$IMG" bash -c \
    "python3 /s/dp_config.py $d $den $T /b /o /o/$d.json && cd /opt/dreamplace && /usr/bin/time -v python3 dreamplace/Placer.py /o/$d.json" \
    > "$O/$d.log" 2>&1
  echo "$d rc=$? $(grep -E 'placement takes' "$O/$d.log" | tail -1)"
done
