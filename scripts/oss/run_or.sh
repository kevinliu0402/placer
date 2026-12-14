#!/bin/bash
# OpenROAD (RePlAce + OpenDP) on ISPD 2015 designs, in the OpenROAD-flow-scripts image:
#   scripts/oss/run_or.sh <benchmark dir> <out dir> <threads> [designs...]
# Without designs, all Suite A designs. DPL_OPTS is passed to detailed_placement.
IMG=${OR_IMAGE:-openroad/orfs:26Q4-712-g4106cd30f}
HERE=$(cd "$(dirname "$0")" && pwd)
B=$(cd "$1" && pwd); mkdir -p "$2"; O=$(cd "$2" && pwd); T=$3; shift 3
ds=${*:-$(ls "$B" | grep mgc_ | grep -v superblue)}
for d in $ds; do
  lim=$(tr -d '\r' < "$B/$d/placement.constraints" | grep -o "[0-9.]*")
  den=$(awk -v l="$lim" 'BEGIN{printf "%.3f", l/100}')
  docker run --rm -v "$B:/b:ro" -v "$O:/o" -v "$HERE:/s:ro" -e B=/b/$d -e D=$d -e LIM=$den -e OUT=/o \
    -e THREADS=$T -e DPL_OPTS="${DPL_OPTS:-}" "$IMG" \
    /OpenROAD-flow-scripts/tools/install/OpenROAD/bin/openroad -no_init -no_splash -exit /s/or_place.tcl \
    < /dev/null > "$O/$d.log" 2>&1
  echo "$d rc=$? $(grep OR_TIME "$O/$d.log")"
done
