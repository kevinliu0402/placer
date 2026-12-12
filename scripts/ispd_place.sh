#!/bin/bash
# Places ISPD 2015 contest designs with the placer.
#   scripts/ispd_place.sh <benchmark dir> <out dir> [designs...]
# <benchmark dir> holds the extracted contest designs (mgc_fft_1/, ...): each
# has tech.lef, cells.lef, floorplan.def and placement.constraints. Without
# designs, all Suite A designs (not superblue) are placed. Extra placer options
# can be passed in PL_OPTS (e.g. PL_OPTS=-inflate).
set -u
P=${PLACER:-build/placer}
B=$1; O=$2; shift 2
mkdir -p "$O"
ds=${*:-$(ls "$B" | grep mgc_ | grep -v superblue)}
for d in $ds; do
  # the contest density limit (maximum_utilization=X%) is the target density
  lim=$(tr -d '\r' < "$B/$d/placement.constraints" | grep -o "[0-9.]*")
  den=$(awk -v l="$lim" 'BEGIN{printf "%.3f", l/100}')
  case $d in
    # superblue: M1 pins clear of macro obstructions on metal1 and of the
    # short metal2 straps along the row edges (0.15 um), routing on metal2-7.
    # Rows are half empty, so blocked cells go to the nearest free gap
    # (in-row re-placement first is far slower here and not needed).
    *superblue*) extra="-pin_obs metal1 -pin_obs metal2 -pin_obs_margin 0.15 -route_layers 2 7" ;;
    # Suite A: M1 pins must keep clear of the metal2 power stripes (0.2 um:
    # metal2 spacing plus half a via pad), routing on metal2-5
    *) extra="-pin_obs metal2 -pin_obs_margin 0.2 -pin_repair_local -route_layers 2 5" ;;
  esac
  "$P" -lef "$B/$d/tech.lef" -lef "$B/$d/cells.lef" -def "$B/$d/floorplan.def" -out "$O/$d.def" \
    -density "$den" -fof -route_derate 0.7 $extra ${PL_OPTS:-} > "$O/$d.log" 2>&1
  echo "$d rc=$? $(grep -E '^hpwl' "$O/$d.log" | cut -d, -f1)"
done
