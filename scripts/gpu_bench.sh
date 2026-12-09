#!/bin/bash
# GPU vs CPU global placement benchmark (the numbers in the README's GPU section).
# Needs a CUDA build (make GPU=1), the ASAP7 LEFs (scripts/fetch_asap7_lef.sh)
# and the AES floorplan DEF as the first argument. Synthetic designs come from
# scripts/gen_synth.py. CPU runs above 50k cells are capped at 60 Nesterov
# iterations (time per iteration only).
#   scripts/gpu_bench.sh aes_floorplan.def [tmpdir] > bench.log
set -u
cd "$(dirname "$0")/.."
AES=$1
T=${2:-/tmp}
L="-lef lef/asap7sc7p5t_28_R_4x_220121a.lef -lef lef/asap7sc7p5t_28_L_4x_220121a.lef -lef lef/asap7sc7p5t_28_SL_4x_220121a.lef"
run() { tag=$1; shift; echo "=== $tag"; ./build/placer $L "$@" 2>&1 | grep -E "^(design|profile|legalize|legal|hpwl|error)|global done"; }
A="-def $AES -density 0.9 -bins 128 -pin_obs M3"
run aes_cpu $A -out $T/aes_cpu.def -profile -quiet
run aes_gpu $A -out $T/aes_gpu.def -gpu
run aes_gpu_prof $A -out $T/x.def -gpu -profile -quiet
run aes_fp64 $A -out $T/aes_fp64.def -gpu_fp64 -profile -quiet
for n in 20000 50000 100000 200000 500000 1000000; do
  python3 scripts/gen_synth.py $n $T/s$n.def.gz
  D="-def $T/s$n.def.gz"
  run s${n}_gpu $D -out $T/s${n}_gpu.def -gpu
  run s${n}_gpu_prof $D -out $T/x.def -gpu -profile -quiet -no_detail
  run s${n}_fp64 $D -out $T/x.def -gpu_fp64 -profile -quiet -no_detail
  if [ $n -le 50000 ]; then run s${n}_cpu $D -out $T/s${n}_cpu.def -profile -quiet; fi
  run s${n}_cpu60 $D -out $T/x.def -max_iters 60 -no_detail -profile -quiet
done
echo ALLDONE
