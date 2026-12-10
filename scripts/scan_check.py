#!/usr/bin/env python3
"""Check scan chains in a gate-level netlist against a scan DEF.

From each chain's START, follow the net to the scan input (IN pin) of a flop
of that chain, then that flop's scan output (OUT pin) net, and so on, until the
net reaches the chain's STOP. Passes when every chain ends at its STOP and every
flop of the scan DEF is visited exactly once. The chain membership may differ
from the scan DEF's (flops can move between chains of one partition); only the
set of flops must match.

  scan_check.py netlist.v chains.scandef
"""
import re
import sys


def read_scandef(path):
    toks = [t for t in re.findall(r"[();]|[^\s();]+", open(path).read())]
    i = toks.index("SCANCHAINS") + 2
    if toks[i] == ";":
        i += 1
    chains = []
    while toks[i] != "END":
        assert toks[i] == "-", toks[i]
        ch = {"name": toks[i + 1], "flops": {}}
        i += 2
        common = {}
        while toks[i] != ";":
            assert toks[i] == "+", toks[i]
            k = toks[i + 1]
            i += 2
            if k in ("START", "STOP"):
                ch[k] = (toks[i], toks[i + 1])
                i += 2
            elif k == "COMMONSCANPINS":
                while toks[i] == "(":
                    common[toks[i + 1]] = toks[i + 2]
                    i += 4
            elif k in ("FLOATING", "ORDERED"):
                while toks[i] not in ("+", ";"):
                    name = toks[i]
                    pins = dict(common)
                    i += 1
                    while toks[i] == "(":
                        pins[toks[i + 1]] = toks[i + 2]
                        i += 4
                    ch["flops"][unescape(name)] = (pins["IN"], pins["OUT"])
            else:
                while toks[i] not in ("+", ";"):
                    i += 1
        i += 1
        chains.append(ch)
    return chains


def unescape(s):
    return s.replace("\\", "")


def read_netlist(path):
    """{(inst, pin): net} for every instance pin, top module only (flat netlist)."""
    text = open(path).read()
    text = re.sub(r"//[^\n]*", "", text)
    conn = {}
    # escaped identifiers end at whitespace: normalise them to plain names
    def ident(s):
        s = s.strip()
        return s[1:].strip() if s.startswith("\\") else s
    for m in re.finditer(r"(?m)^\s*(\w+)\s+(\\\S+|\w+)\s*\((.*?)\)\s*;", text, re.S):
        cell, inst, body = m.group(1), ident(m.group(2)), m.group(3)
        if cell in ("module", "input", "output", "wire", "inout", "assign"):
            continue
        for p in re.finditer(r"\.(\w+)\s*\(\s*(\\\S+\s|[^()]*?)\s*\)", body):
            conn[(inst, p.group(1))] = ident(p.group(2))
    return conn


def main():
    netlist, scandef = sys.argv[1], sys.argv[2]
    chains = read_scandef(scandef)
    conn = read_netlist(netlist)
    loads = {}  # net -> [(inst, pin)]
    for (inst, pin), net in conn.items():
        loads.setdefault(net, []).append((inst, pin))
    flop_pins = {}
    for ch in chains:
        flop_pins.update(ch["flops"])

    def net_of(comp, pin):
        if comp == "PIN":
            return pin
        return conn.get((unescape(comp), pin))

    visited, ok = set(), True
    for ch in chains:
        net = net_of(*ch["START"])
        stop = net_of(*ch["STOP"])
        n = 0
        while net != stop:
            nxt = [i for i, p in loads.get(net, []) if i in flop_pins and p == flop_pins[i][0] and i not in visited]
            if len(nxt) != 1:
                print("chain %s: after %d flops, net %s feeds %d unvisited scan inputs" % (ch["name"], n, net, len(nxt)))
                ok = False
                break
            visited.add(nxt[0])
            n += 1
            net = conn.get((nxt[0], flop_pins[nxt[0]][1]))
        print("chain %s: %d flops, %s" % (ch["name"], n, "reaches STOP" if net == stop else "BROKEN"))
    missing = set(flop_pins) - visited
    if missing:
        ok = False
        print("%d flops not on any chain, e.g. %s" % (len(missing), sorted(missing)[:3]))
    print("PASS" if ok else "FAIL", "-", len(visited), "of", len(flop_pins), "flops")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
