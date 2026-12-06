#!/bin/sh
# Downloads the ASAP7 7.5-track cell LEFs (4x scaled, R/L/SL threshold
# voltages) from the public ASAP7 repository (BSD-3 license) into lef/.
# Every macro the AES benchmark uses is identical to the course-flow copies
# (only the decap cells differ).
set -eu
cd "$(dirname "$0")/.."
base=https://raw.githubusercontent.com/The-OpenROAD-Project/asap7sc7p5t_28/main/LEF/scaled
mkdir -p lef
for vt in R L SL; do
  f=asap7sc7p5t_28_${vt}_4x_220121a.lef
  [ -f "lef/$f" ] && continue
  echo "fetching $f"
  curl -sSfL -o "lef/$f" "$base/$f"
done
ls lef | wc -l | xargs echo "LEF files in lef/:"
