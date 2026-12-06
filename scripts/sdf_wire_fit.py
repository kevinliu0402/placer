#!/usr/bin/env python3
"""Fit the placer's wire-delay coefficient to Innovus interconnect delays.

    sdf_wire_fit.py <fit.sdf> <fit_wire.tsv> [<holdout.sdf> <holdout_wire.tsv>]

wire.tsv comes from `PL_DUMP_WIRE=wire.tsv placer -eval placed.def ...` (with
timing options) on the placement the SDF was written for. It has one row per
driver-to-sink connection with the model inputs d (um) and C (fF). The fit is
delay = k * d * C through the origin, using the larger of the rise/fall
INTERCONNECT values. Clock and reset nets (ideal or false-path) are left out.
"""
import csv, re, sys
import numpy as np

SKIP = ("clk", "reset_n")


def load(sdf, wire):
    txt = open(sdf).read()
    ic = {}
    for a, b, r, f in re.findall(r"\(INTERCONNECT\s+(\S+)\s+(\S+)\s+\(([^)]*)\)\s*\(([^)]*)\)", txt):
        g = lambda t: max(float(x) for x in t.split(":") if x)
        ic[(a.replace("\\", ""), b.replace("\\", ""))] = max(g(r), g(f))
    rows = [r for r in csv.DictReader(open(wire), delimiter="\t") if r["from"] not in SKIP]
    x = [(float(r["dist_um"]) * float(r["c_total_ff"]), ic[(r["from"], r["to"])]) for r in rows
         if (r["from"], r["to"]) in ic]
    return np.array(x)


def r2(y, p):
    return 1 - ((y - p) ** 2).sum() / ((y - y.mean()) ** 2).sum()


A = load(sys.argv[1], sys.argv[2])
k = A[:, 0] @ A[:, 1] / (A[:, 0] @ A[:, 0])
print(f"connections {len(A)}  k = {k:.5f} ps/(um*fF)  R^2 {r2(A[:, 1], k * A[:, 0]):.3f}")
if len(sys.argv) > 4:
    B = load(sys.argv[3], sys.argv[4])
    print(f"holdout connections {len(B)}  R^2 {r2(B[:, 1], k * B[:, 0]):.3f}")
