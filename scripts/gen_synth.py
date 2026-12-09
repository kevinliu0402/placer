#!/usr/bin/env python3
"""Synthetic placement benchmark in DEF, sized by cell count, for runtime scaling.

Uses ASAP7 R cells (INV, NAND2, NOR2, AOI21, DFF). Each cell gets a hidden spot
on a square grid; every output net drives 1-4 sinks drawn near the driver
(distance ~ geometric), plus a few long 20-60 pin nets, so connectivity is
local like a real netlist (a placer can find a short layout). I/O pins sit on
the die edge. The die is sized for the given utilization; all cells unplaced.

  gen_synth.py N out.def.gz [--util 0.6] [--seed 1]
"""
import argparse
import gzip
import math
import random

DBU = 4000
ROW_H = 4320   # 1.08 um
SITE = 864     # 0.216 um
# name, width in sites, input pins, output pin
CELLS = [
    ("INVx1_ASAP7_75t_R", 3, ["A"], "Y"),
    ("NAND2xp5_ASAP7_75t_R", 4, ["A", "B"], "Y"),
    ("NOR2xp33_ASAP7_75t_R", 4, ["A", "B"], "Y"),
    ("AOI21xp5_ASAP7_75t_R", 5, ["A1", "A2", "B"], "Y"),
    ("DFFHQNx1_ASAP7_75t_R", 20, ["D"], "QN"),
]
MIX = [0.25, 0.25, 0.2, 0.2, 0.1]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("n", type=int)
    ap.add_argument("out")
    ap.add_argument("--util", type=float, default=0.6)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    rng = random.Random(a.seed)
    n = a.n
    kinds = rng.choices(range(len(CELLS)), weights=MIX, k=n)
    area = sum(CELLS[k][1] * SITE * ROW_H for k in kinds)
    side = math.sqrt(area / a.util)
    nrows = max(2, int(side / ROW_H))
    nsites = max(10, int(area / a.util / nrows / ROW_H / SITE) + 1)
    W, H = nsites * SITE, nrows * ROW_H

    g = math.ceil(math.sqrt(n))
    spot = list(range(g * g))
    rng.shuffle(spot)
    spot = spot[:n]
    at = {}  # grid spot -> cell
    for c, s in enumerate(spot):
        at[s] = c

    def near(c, r):
        s = spot[c]
        x, y = s % g, s // g
        for _ in range(20):
            d = 1 + min(int(rng.expovariate(1 / r)), g)
            t = rng.random() * 2 * math.pi
            xx, yy = x + int(round(d * math.cos(t))), y + int(round(d * math.sin(t)))
            if 0 <= xx < g and 0 <= yy < g and (yy * g + xx) in at and at[yy * g + xx] != c:
                return at[yy * g + xx]
        return rng.randrange(n)

    free = {c: list(CELLS[kinds[c]][2]) for c in range(n)}  # unconnected inputs
    nets = []  # list of [(comp or None, pin)]
    for c in range(n):
        drv = [(c, CELLS[kinds[c]][3])]
        fo = rng.choices([1, 2, 3, 4], weights=[45, 30, 15, 10])[0]
        for _ in range(fo):
            s = near(c, 2.0)
            if free[s]:
                drv.append((s, free[s].pop()))
        if len(drv) > 1:
            nets.append(drv)
    # a few long nets
    for _ in range(max(1, n // 2000)):
        c = rng.randrange(n)
        net = [(c, None)]
        for _ in range(rng.randint(20, 60)):
            s = near(c, 6.0)
            if free[s]:
                net.append((s, free[s].pop()))
        if len(net) > 2:
            nets.append(net[1:] if net[0][1] is None else net)
    # leftover inputs go to I/O pins on the die edge (shared, up to 8 per pin)
    pins = []
    left = [(c, p) for c in range(n) for p in free[c]]
    rng.shuffle(left)
    left.sort(key=lambda cp: spot[cp[0]] % g)  # roughly by x
    for i in range(0, len(left), 8):
        pins.append(left[i:i + 8])

    o = gzip.open(a.out, "wt") if a.out.endswith(".gz") else open(a.out, "w")
    o.write(f"VERSION 5.8 ;\nDIVIDERCHAR \"/\" ;\nBUSBITCHARS \"[]\" ;\nDESIGN synth{n} ;\n"
            f"UNITS DISTANCE MICRONS {DBU} ;\nDIEAREA ( 0 0 ) ( {W} {H} ) ;\n")
    for r in range(nrows):
        o.write(f"ROW ROW_{r} asap7sc7p5t 0 {r * ROW_H} {'FS' if r % 2 else 'N'} DO {nsites} BY 1 STEP {SITE} 0 ;\n")
    o.write(f"PINS {len(pins)} ;\n")
    for i, _ in enumerate(pins):
        t = (i + 0.5) / len(pins)
        side_ = i % 4
        x, y = [(0, int(t * H)), (W, int(t * H)), (int(t * W), 0), (int(t * W), H)][side_]
        o.write(f"- io{i} + NET io{i} + DIRECTION INPUT + USE SIGNAL\n  + LAYER M4 ( -50 -50 ) ( 50 50 )\n"
                f"  + FIXED ( {x} {y} ) N ;\n")
    o.write("END PINS\n")
    o.write(f"COMPONENTS {n} ;\n")
    for c in range(n):
        o.write(f"- u{c} {CELLS[kinds[c]][0]} ;\n")
    o.write("END COMPONENTS\n")
    o.write(f"NETS {len(nets) + len(pins)} ;\n")
    for i, net in enumerate(nets):
        o.write(f"- n{i} " + " ".join(f"( u{c} {p} )" for c, p in net) + " + USE SIGNAL ;\n")
    for i, pl in enumerate(pins):
        o.write(f"- io{i} ( PIN io{i} ) " + " ".join(f"( u{c} {p} )" for c, p in pl) + " + USE SIGNAL ;\n")
    o.write("END NETS\nEND DESIGN\n")
    o.close()
    print(f"synth{n}: {n} cells, {len(nets) + len(pins)} nets, {len(pins)} I/O, {nrows} rows x {nsites} sites, "
          f"util {area / (W * H):.3f}")


if __name__ == "__main__":
    main()
