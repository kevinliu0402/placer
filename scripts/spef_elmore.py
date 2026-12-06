#!/usr/bin/env python3
"""Elmore delay from each net's driver to each sink in a SPEF (RC tree), with
the driver-to-sink Manhattan distance and the net's total capacitance.

  spef_elmore.py design.spef > elmore.tsv

Columns: net, sink, dist_um, hpwl_um, pins, c_total_ff, elmore_ps.
Coupling caps are taken as grounded. Loops in the resistor graph are cut by
using a shortest-resistance spanning tree from the driver.
"""
import heapq, sys
from collections import defaultdict


def main():
    names = {}
    out = sys.stdout
    out.write("net\tsink\tdist_um\thpwl_um\tpins\tc_total_ff\telmore_ps\n")
    sec = None
    net = None
    with open(sys.argv[1]) as f:
        for line in f:
            t = line.split()
            if not t:
                continue
            if t[0] == "*NAME_MAP":
                sec = "map"; continue
            if sec == "map" and t[0].startswith("*") and len(t) == 2 and t[0][1:].isdigit():
                names[t[0]] = t[1]; continue
            if t[0] == "*D_NET":
                net = {"name": t[1], "conn": [], "cap": defaultdict(float), "res": []}
                sec = None; continue
            if net is None:
                continue
            if t[0] in ("*CONN", "*CAP", "*RES"):
                sec = t[0]; continue
            if t[0] == "*END":
                emit(net, names, out); net = None; sec = None; continue
            if sec == "*CONN" and t[0] in ("*I", "*P"):
                xy = None
                if "*C" in t:
                    i = t.index("*C"); xy = (float(t[i + 1]), float(t[i + 2]))
                load = float(t[t.index("*L") + 1]) if "*L" in t else 0.0
                d = t[2]
                drv = d == "O" if t[0] == "*I" else d == "I"
                net["conn"].append((t[1], drv, xy, load))
            elif sec == "*CAP":
                if len(t) == 3:
                    net["cap"][t[1]] += float(t[2])
                else:  # coupling, grounded
                    net["cap"][t[1]] += float(t[3])
            elif sec == "*RES":
                net["res"].append((t[1], t[2], float(t[3])))


def emit(net, names, out):
    drv = [c for c in net["conn"] if c[1]]
    sinks = [c for c in net["conn"] if not c[1]]
    if len(drv) != 1 or not sinks or not net["res"]:
        return
    d0 = drv[0]
    adj = defaultdict(list)
    for a, b, r in net["res"]:
        adj[a].append((b, r)); adj[b].append((a, r))
    cap = dict(net["cap"])
    for c in sinks:
        cap[c[0]] = cap.get(c[0], 0.0) + c[3]  # pin cap at the sink node
    # spanning tree by shortest resistance from the driver
    dist = {d0[0]: 0.0}; par = {d0[0]: None}; pr = {}
    pq = [(0.0, d0[0])]
    order = []
    while pq:
        dd, u = heapq.heappop(pq)
        if dd > dist[u]:
            continue
        order.append(u)
        for v, r in adj[u]:
            if v not in dist or dd + r < dist[v]:
                dist[v] = dd + r; par[v] = u; pr[v] = r
                heapq.heappush(pq, (dd + r, v))
    down = {u: cap.get(u, 0.0) for u in order}
    for u in reversed(order):
        p = par[u]
        if p is not None:
            down[p] += down[u]
    el = {d0[0]: 0.0}
    for u in order:
        p = par[u]
        if p is not None:
            el[u] = el[p] + pr[u] * down[u]
    ctot = sum(net["cap"].values()) + sum(c[3] for c in sinks)
    xs = [c[2][0] for c in net["conn"] if c[2]]; ys = [c[2][1] for c in net["conn"] if c[2]]
    hpwl = (max(xs) - min(xs) + max(ys) - min(ys)) if xs else 0.0
    nm = names.get(net["name"], net["name"])
    for c in sinks:
        if c[0] not in el or not c[2] or not d0[2]:
            continue
        dist_um = abs(c[2][0] - d0[2][0]) + abs(c[2][1] - d0[2][1])
        # units: ohm * pF = ps
        out.write(f"{nm}\t{c[0]}\t{dist_um:.3f}\t{hpwl:.3f}\t{len(net['conn'])}\t{ctot*1e3:.4f}\t{el[c[0]]:.4f}\n")


main()
