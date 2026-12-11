#!/bin/bash
# Conformal LEC of a scan-reordered netlist against the original:
#   scan_lec.sh <golden.v> <revised.v> <top> <scan_enable_port> <out_dir> <lib.lib[.gz]>...
# Runs two comparisons:
#   functional: scan enable tied to 0 on both sides. Reordering only rewires scan
#               inputs, so every compare point must be equivalent.
#   scan:       no constraint. The scan paths differ, so flops whose scan input moved
#               must come out non-equivalent (shows the check can see the change).
# Needs `lec` (Conformal) on PATH. Gzipped liberty files are unpacked into <out_dir>.
set -euo pipefail
G="$(realpath "${1:?golden}")"; R="$(realpath "${2:?revised}")"; TOP="${3:?top}"; SE="${4:?scan enable}"
OUT="${5:?out_dir}"; shift 5
mkdir -p "$OUT/lib"; OUT="$(realpath "$OUT")"
libs=()
for f in "$@"; do
  case "$f" in
    *.gz) b="$OUT/lib/$(basename "${f%.gz}")"; zcat "$f" > "$b"; libs+=("$b") ;;
    *) libs+=("$(realpath "$f")") ;;
  esac
done
for mode in functional scan; do
  {
    echo "set log file $OUT/lec_$mode.log -replace"
    echo "set dofile abort exit"
    echo "read library -both -liberty ${libs[*]}"
    echo "read design -golden -verilog $G"
    echo "read design -revised -verilog $R"
    echo "set root module $TOP -both"
    [ "$mode" = functional ] && echo "add pin constraints 0 $SE -both"
    echo "set system mode lec"
    echo "report unmapped points -summary"
    echo "add compared points -all"
    echo "compare"
    echo "report compare data -summary"
    echo "report statistics"
    echo "exit -force"
  } > "$OUT/lec_$mode.do"
  (cd "$OUT" && lec -xl -nogui -dofile "lec_$mode.do" > "lec_$mode.out" 2>&1) || true
  echo "== $mode"
  awk '/Command: report compare data/{f=1} f&&/^(Equivalent|Non-equivalent|Abort|Not-compared)/{print} /Command: report statistics/{f=0}' \
    "$OUT/lec_$mode.log" | grep . || echo "no compare results (see $OUT/lec_$mode.log)"
done
