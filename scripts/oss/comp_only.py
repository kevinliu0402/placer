"""Keeps only the placement of a placed DEF (header + COMPONENTS), so every placer's result
is judged on the contest floorplan alone (no tracks, rows or nets written by the placer).
   python3 comp_only.py <placed.def> <out.def>"""
import re, sys
src = open(sys.argv[1]).read()
head = [l for l in src.split("\n")[:60]
        if re.match(r"\s*(VERSION|DIVIDERCHAR|BUSBITCHARS|DESIGN|UNITS)\b", l)]
comp = re.search(r"^COMPONENTS .*?^END COMPONENTS", src, re.S | re.M).group(0)
open(sys.argv[2], "w").write("\n".join(head) + "\n\n" + comp + "\n\nEND DESIGN\n")
