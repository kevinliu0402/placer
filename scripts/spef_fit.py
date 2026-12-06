#!/usr/bin/env python3
"""Fit wire capacitance per micron of HPWL from a pre-route SPEF.

    spef_fit.py <design.spef> <nets.tsv>

nets.tsv comes from `placer -eval placed.def -dump_nets nets.tsv` on the same
placement the SPEF was extracted from. The total capacitance of each *D_NET is
the wire capacitance (pin capacitance is not in SPEF). Prints the least-squares
slope through the origin, its R^2, and the slope by pin-count bucket.
"""
import sys


def unescape(s):
    out, i = [], 0
    while i < len(s):
        if s[i] == "\\" and i + 1 < len(s):
            i += 1
        out.append(s[i])
        i += 1
    return "".join(out)


def read_spef(path):
    names, caps, unit = {}, {}, 1.0
    in_map = False
    with open(path) as f:
        for line in f:
            t = line.split()
            if not t:
                continue
            if t[0] == "*C_UNIT":
                scale = {"FF": 1.0, "PF": 1000.0}[t[2].upper()]
                unit = float(t[1]) * scale
            elif t[0] == "*NAME_MAP":
                in_map = True
            elif in_map and t[0].startswith("*") and len(t) == 2 and t[0][1:].isdigit():
                names[t[0]] = t[1]
            elif t[0] == "*D_NET":
                in_map = False
                n = names.get(t[1], t[1])
                caps[unescape(n)] = float(t[2]) * unit
    return caps


def main():
    caps = read_spef(sys.argv[1])
    rows = []
    with open(sys.argv[2]) as f:
        next(f)
        for line in f:
            name, pins, hp = line.rstrip("\n").split("\t")
            c = caps.get(unescape(name))
            if c is not None and float(hp) > 0:
                rows.append((int(pins), float(hp), c))
    print("nets matched: %d of %d in SPEF" % (len(rows), len(caps)))
    sxy = sum(h * c for _, h, c in rows)
    sxx = sum(h * h for _, h, c in rows)
    k = sxy / sxx
    mean = sum(c for *_, c in rows) / len(rows)
    ss_tot = sum((c - mean) ** 2 for *_, c in rows)
    ss_res = sum((c - k * h) ** 2 for _, h, c in rows)
    print("wire cap = %.4f fF/um x HPWL, R^2 %.3f" % (k, 1 - ss_res / ss_tot))
    tot_c = sum(c for *_, c in rows)
    tot_h = sum(h for _, h, _ in rows)
    print("total: %.1f pF over %.0f um HPWL = %.4f fF/um" % (tot_c / 1000, tot_h, tot_c / tot_h))
    for lo, hi in ((2, 2), (3, 3), (4, 5), (6, 10), (11, 50), (51, 10**9)):
        sel = [(h, c) for p, h, c in rows if lo <= p <= hi]
        if sel:
            print("  pins %s: %5d nets, %.4f fF/um" % ("%d-%s" % (lo, hi if hi < 10**9 else "") if lo != hi else lo,
                                                     len(sel), sum(c for _, c in sel) / sum(h for h, _ in sel)))


if __name__ == "__main__":
    main()
