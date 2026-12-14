# placer

An analytical standard-cell placer in C++17: global placement, legalization
and detailed placement. It reads LEF/DEF and writes the placed DEF.
It was tested on an AES core in 4x-scaled ASAP7 (15,468 movable cells, 15,512
nets), two more course designs, the 13 Suite A designs of the ISPD 2015
placement contest (fixed macros, fence regions, density limits, a dense power
mesh) and two of its superblue designs (0.7M–0.9M cells). Cadence Innovus judged its output against Innovus's own `place_design`
on the same floorplans, and on ISPD 2015 also against OpenROAD and DREAMPlace.

```
LEF + floorplan DEF
  -> B2B quadratic placement (conjugate gradients)        initial point
  -> Nesterov on WA wirelength + electrostatic density    global placement
  -> Abacus                                               legalization
  -> pin-access repair                                    signal pins off M3 power stripes
  -> cell moves, swaps and 3-cell reorders                detailed placement
  -> legality check, placed DEF
```

Timing (optional) uses [sta-engine](https://github.com/kevinliu0402/sta-engine),
a separate static timing analyzer. It times the design at the current cell
positions and drives the timing-driven net weights.

## Results

Same floorplan, netlist and welltaps for all runs. Every placement was loaded
into Innovus 21.1 and judged with the same steps:

- `check_place`;
- early global routing;
- `time_design -pre_cts`, at the slow corner with 1 GHz ideal clocks.

Innovus `place_design` was run with `-no_pre_place_opt`, so no run changes the
netlist.

| Placement | check_place | Routed wire (eGR, µm) | WNS (ps) | TNS (ns) | Place time |
|---|---:|---:|---:|---:|---:|
| Innovus, wirelength mode | 0 | 231,625 | −948 | −1,019 | 105 s ¹ |
| Innovus, timing-driven | 0 | 242,498 | −1,015 | −942 | 198 s ¹ |
| **This placer, wirelength** | **0** | **193,013 (−17%)** | **−918** | −1,158 | **25 s** ² |
| **This placer, timing-driven** | **0** | **202,765 (−12%)** | **−809** | −1,169 | **30 s** ² |

¹ Innovus on an 8-core i9-11900 server, up to 8 threads.
² One thread on a laptop i7-9750H. The two machines differ; the times are
indicative only.

Both tools left global-routing congestion at 0 hotspots on this floorplan
(30% utilization).

What the numbers say:

- **Wirelength mode:** routes with 17% less wire than Innovus's wirelength mode,
  with about the same worst slack (−918 vs −948 ps) but 14% worse TNS.
- **Timing-driven mode:** has the best worst slack of all runs, 139 ps better
  than Innovus's wirelength mode and 206 ps better than its timing-driven mode.
  It routes with 12% less wire than Innovus's wirelength mode. Its TNS is
  15–24% worse than Innovus's and level with this placer's wirelength mode
  (−1,169 vs −1,158 ns): the timing model predicted an 18% TNS gain from
  timing-driven weights, and Innovus does not see it.
- **Run to run:** a given build and input give the same placement. TNS depends
  on the random start of the filler cells and on the timing model: earlier
  builds of the timing-driven mode gave TNS from −1,023 to −1,213 ns and WNS
  from −769 to −809 ps. Treat the TNS gap as ±15%.
- **Legality:** every placement passes Innovus `check_place`.

Effect of the target density on the wirelength run, as judged by Innovus:

| Target density | HPWL (µm) | Routed wire (µm) | WNS (ps) | TNS (ns) |
|---|---:|---:|---:|---:|
| 1.0 | 184,593 | 192,365 | −1,221 | −1,339 |
| 0.9 | 185,218 | 193,013 | −918 | −1,158 |
| 0.8 | 191,329 | 199,088 | −975 | −1,635 |

0.9 is the default for these runs (`-density 0.9`).

### More designs

Two more designs went through the same flow (Genus + Innovus, ASAP7, 1 GHz)
and the same judging as AES, each at 30% and 60% utilization. Every placement
in this table passes `check_place`, and early global routing has 0% overflow
on all of them. Full numbers are in
[bench/designs_innovus.csv](bench/designs_innovus.csv).

- **`systolic_mac`** (28,965 cells): an 8×8 output-stationary systolic array
  of 8-bit multiply-accumulate units, written for this test
  ([designs/systolic_mac](designs/systolic_mac)).
- **`fir_core`** (7,350 cells): a 64-tap FIR filter with a pipelined MAC and a
  clock-gated ALU, from an earlier course lab. For synthesis its behavioural
  clock gate is replaced by the ASAP7 clock-gating cell (ICGx1).

| Design, utilization | Innovus wl: wire / WNS | Innovus td: wire / WNS | **Placer wl: wire / WNS** | **Placer td: wire / WNS** |
|---|---|---|---|---|
| fir_core, 30% | 117,451 / −309 | 120,658 / −300 | **114,680 (−2.4%)** / −251 | 122,521 / **−125** |
| fir_core, 60% | 115,776 / −308 | 118,053 / −280 | **111,025 (−4.1%)** / −318 | 119,404 / **−142** |
| systolic_mac, 30% | 357,046 / −537 | 366,523 / −635 | **329,541 (−7.7%)** / −709 | 384,880 / **−294** |
| systolic_mac, 60% | 345,009 / −593 | 352,578 / −618 | **315,530 (−8.5%)** / −556 | 379,632 / **−240** |

Wire is early-global-route wirelength in µm; WNS in ps. The percentage is the
change from Innovus's wirelength mode.

What carries over from AES:

- **Wirelength mode routes with the least wire in every case:** 2–9% less
  than Innovus's wirelength mode (AES: 17%).
- **Timing-driven mode has the best WNS in every case:** 138–353 ps better
  than the better of Innovus's two modes. It pays 3–10% more wire than
  Innovus's wirelength mode.
- **TNS is mixed, as on AES.** Timing-driven TNS is 13–19% better than
  Innovus's best on the FIR, but 14–40% worse on the systolic array (−91.8 vs
  −65.4 ns at 60%). The timing weights fix the worst paths and leave many
  near-critical ones.
- **Run time:** 12–60 s on one laptop thread, vs 50–267 s for Innovus with up
  to 8 threads. As before, the machines differ.

The Genus SDCs were read with `group_path`, `set_clock_gating_check` and
`set_wire_load_mode` removed. The placer's SDC reader does not support them;
they do not change timing after placement. The flops behind the FIR's clock
gate are timed: the placer's worst FIR path ends at one of them.

### Power-driven placement

A net's switching power is ½ · C · V² · (toggles per second), and placement
changes only the wire part of C, which grows with the net's length. So the
switching power of the wires is proportional to the sum over nets of
toggle rate × length. With `-saif act.saif -power`, the placer reads each net's
toggle count from a SAIF file and weights the net in the wirelength objective:

    w = (1 − β) + β · rate / mean_rate     (capped at 4; -power_beta β, default 0.5)

β = 0 is plain wirelength and β = 1 is wire switching power alone. The blend
keeps quiet nets (resets, high accumulator bits) from stretching. Clock nets
(nets that reach a LEF pin with `USE CLOCK`) keep weight 1, because clock tree
synthesis replaces them.

The activity came from gate-level simulation. VCS ran each design's
self-checking testbench on the synthesized netlist at 1 GHz, zero delay, and
wrote the toggle counts as SAIF:

- **systolic_mac:** random 8-bit operands, 200 tiles (13,248 checks pass).
  Activity is even: half the nets toggle on 11–16% of cycles.
- **fir_core:** the course testbench (coefficient load, impulse, step,
  100 random samples). Activity is skewed: the mean is 3.7% of cycles.

Innovus read the same SAIF for every placement (100% of nets annotated),
after early global routing and RC extraction. Net switching power in mW
(`report_power`, slow corner; [bench/power_innovus.csv](bench/power_innovus.csv)):

| Design, utilization | Innovus wl | Placer wl | **Placer, β = 0.5** | Placer, β = 0.75 |
|---|---:|---:|---:|---:|
| systolic_mac, 30% | 1.203 | 1.181 | **1.169 (−1.0%)** | 1.163 (−1.5%) |
| systolic_mac, 60% | 1.198 | 1.172 | **1.153 (−1.6%)** | 1.143 (−2.5%) |
| fir_core, 30% | 0.0943 | 0.0942 | **0.0872 (−7.4%)** | 0.0859 (−8.8%) |
| fir_core, 60% | 0.0944 | 0.0927 | **0.0867 (−6.5%)** | 0.0856 (−7.6%) |

Percentages are against the placer's wirelength mode (β = 0).

- **Held-out activity:** the systolic placements were also judged with the
  activity of a different random seed. The reductions are the same (−1.0%,
  −1.6%; −1.5%, −2.4%), so the weights did not fit one simulation run.
- **Wire and timing at β = 0.5:** eGR wire changes by +0.3% and −1.1% on the
  systolic array and by +1.8% and +3.4% on the FIR. WNS is better in all four
  cases (by 33–262 ps). TNS is better on the FIR, and 3% and 45% worse on the
  systolic array.
- **β = 0.75** saves more, at up to 9.5% more wire (FIR, 60%). **β = 1** on the
  systolic array (30%) saves 1.9% but routes with 15% more wire.
- **With timing-driven mode** (`-td -power`): net switching power is 0.5–1.1%
  lower on the systolic array and 6.4–6.5% lower on the FIR than `-td` alone.
  WNS stays within 50 ps of `-td`.
- **Small share of the total:** the placer's own estimate (sum of toggle rate ×
  HPWL) drops 5–7% on the systolic array and 28–29% on the FIR. Innovus's net
  switching power drops a fifth to a quarter as much. That implies most of
  the switched capacitance is cell pins, which placement does not change. Before CTS, total power
  (with flop internal power) drops 0.2–0.4%.

**After clock tree synthesis it is mixed.** Each placement went on through
`ccopt_design` and post-CTS setup and hold optimization:

| Design, utilization | Innovus wl: total / clock tree | Placer wl | Placer, β = 0.5 |
|---|---:|---:|---:|
| systolic_mac, 30% | 10.18 / 4.10 | 10.56 / 4.41 | 10.46 / 4.32 (−1.0%) |
| systolic_mac, 60% | 10.04 / 3.99 | 10.77 / 4.41 | 11.06 / 4.72 (+2.7%) |
| fir_core, 30% | 4.18 / 1.92 | 4.39 / 2.07 | 4.20 / 1.93 (−4.2%) |
| fir_core, 60% | 4.09 / 1.84 | 4.32 / 2.05 | 4.41 / 2.11 (+2.0%) |

- **The clock tree is 40–50% of the power after CTS,** and its power moves by
  up to 7% between placements. That swamps the 1–7% saved on the signal
  nets.
- **Innovus's placement gets the cheapest clock tree in every case** (0.5–15%
  less clock power than this placer's two placements), and the lowest total.
- **This placer has no clock-tree model.** The rectilinear spanning tree over the
  flops does not explain the difference: on the FIR this placer's flops span
  about 13% less than Innovus's, yet their clock tree costs more.

## ISPD 2015 benchmarks

The [ISPD 2015 detailed-routing-driven placement contest](http://www.ispd.cc/contests/15/web/benchmarks/ispd_2015_contest_benchmark.tgz)
designs (Mentor Graphics, 65 nm and 28 nm) are not in this repository. They add
what the course designs lack:

- fixed macros with routing obstructions;
- fence regions;
- placement and routing blockages;
- a density limit per design;
- an edge-spacing rule between cell types;
- a dense power mesh: M1 pins must stay clear of the metal2 stripes.

The placer reads all of these. Each of the 13 Suite A designs (29k–155k cells)
was placed with `scripts/ispd_place.sh`, at the contest limit as the target
density. Innovus 21.1 then judged it against its own `place_design` (same limit
as its maximum density, congestion effort high) with `scripts/ispd_judge.tcl`:

- `check_place`;
- early global routing on metal2–5.

Full numbers are in [bench/ispd2015_innovus.csv](bench/ispd2015_innovus.csv).

| Design | Cells | Limit | Fences | Innovus: wire / overflow H, V / viol | **Placer: wire / overflow H, V / viol** | Wire |
|---|---|---|---|---|---|---|
| des_perf_1 | 112,644 | 0.91 | – | 2,323,188 / 28.9, 28.1 / 0 | 1,361,999 / 7.4, 3.7 / 0 | **−41.4%** |
| fft_1 | 32,281 | 0.84 | – | 662,384 / 19.8, 10.1 / 35 | 523,557 / 5.9, 2.0 / 0 | **−21.0%** |
| fft_2 | 32,281 | 0.65 | – | 524,104 / 26.3, 0.2 / 20 | 474,261 / 26.0, 0.3 / 0 | **−9.5%** |
| fft_a | 30,625 | 0.50 | – | 1,106,524 / 10.9, 0.9 / 9 | 857,878 / 6.4, 1.2 / 0 | **−22.5%** |
| fft_b | 30,625 | 0.60 | – | 1,407,165 / 27.7, 3.4 / 18 | 1,135,204 / 15.6, 5.5 / 6 | **−19.3%** |
| matrix_mult_1 | 155,325 | 0.80 | – | 2,599,401 / 9.7, 3.7 / 0 | 2,545,639 / 8.7, 8.5 / 0 | **−2.1%** |
| matrix_mult_a | 149,650 | 0.60 | – | 4,108,286 / 4.5, 2.8 / 0 | 3,929,337 / 3.4, 5.9 / 0 | **−4.4%** |
| matrix_mult_b | 146,435 | 0.60 | 3 | 4,921,917 / 7.0, 2.6 / 2 | 3,959,467 / 5.5, 2.8 / 2 | **−19.6%** |
| edit_dist_a | 127,413 | 0.46 | 1 | 4,853,754 / 18.4, 23.8 / 6 | 4,623,370 / 17.4, 19.6 / 6 | **−4.7%** |
| des_perf_a | 108,288 | 0.43 | 4 | 2,605,104 / 3.1, 3.5 / 10 | 2,630,655 / 5.3, 6.9 / 0 | +1.0% |
| des_perf_b | 112,644 | 0.50 | 12 | 1,814,128 / 0.3, 0.7 / 0 | 1,875,095 / 0.3, 0.7 / 0 | +3.4% |
| pci_bridge32_b | 28,914 | 0.14 | 3 | 911,436 / 0.2, 1.0 / 0 | 968,905 / 0.8, 1.7 / 0 | +6.3% |
| pci_bridge32_a | 29,517 | 0.38 | 4 | 542,219 / 1.5, 2.4 / 0 | 976,752 / 10.6, 13.4 / 0 | +80.1% |

Wire is early-global-route wirelength in µm. Overflow is the share of gcells
over capacity (%), horizontal and vertical. Viol is the number of instances
`check_place` flags. The 6, 6 and 2 on edit_dist_a, fft_b and matrix_mult_b
are the benchmark's own macros, off the manufacturing grid, in both columns.

- **Without fence regions (7 designs), the placer wins on wire every time:**
  2–41% less than Innovus. It also has less horizontal overflow in all 7.
- **Vertical overflow is often worse:** higher on 5 of the 7 (e.g.
  matrix_mult_1: 8.5% vs 3.7%). The placer's hotspot area is also larger on
  fft_a, matrix_mult_a and matrix_mult_b (e.g. 2,078 vs 1,110 on matrix_mult_a).
- **check_place:** apart from those macros, the placer's placements have no
  violations. Innovus's have 9–35 on four designs (pins too close to the power
  mesh), and 10 cells outside their fence on des_perf_a.
  - The placer keeps M1 pins 0.2 µm from the metal2 stripes; that margin
    came from Innovus's reports on fft_1.
  - It also keeps them 0.2 µm from fixed macros' metal2 obstructions: on
    fft_a an M2 output pin abutting a macro was reported as an overlap.
- **With fence regions the result is mixed:** better on matrix_mult_b and
  edit_dist_a, within 1–6% on three designs, and much worse on
  pci_bridge32_a (+80% wire, 10–14% overflow). In pci_bridge32_a the area
  outside the fences is already 54% full against a 38% limit. The placer
  spreads it to the limit and pays in wire; Innovus packs it tighter.
  - Scored by the contest's density penalty, the two end up close:
    f_of 0.21 for the placer vs 0.23 for Innovus.
  - Placing pci_bridge32_a at density 0.6 instead gives HPWL 416k µm,
    f_of 0.24 (Innovus: 391k µm, 0.23).
- **Edge spacing:** the placer's checker finds edge-spacing violations in
  Innovus's placements of all four designs with edge types. `check_place`
  does not flag them. The placer's own placements meet the table.
- **Run time:** 20–333 s for the whole flow on one laptop thread, vs 71–1,015 s
  for Innovus placement with up to 8 threads. The machines differ.
- **Detailed routing (fft_1, fft_a):** NanoRoute (`route_design`) on both
  placements (`PL_ROUTE=1`):

  | Design | Innovus: wire / vias / DRC | **Placer: wire / vias / DRC** | Wire |
  |---|---|---|---|
  | fft_1 | 731,792 / 213,701 / 103,223 | 542,490 / 195,301 / 577 | **−25.9%** |
  | fft_a | 1,455,993 / 239,159 / 1,681 | 1,166,006 / 216,099 / 1,696 | **−19.9%** |

  Wire is routed wirelength in µm; DRC is NanoRoute's final violation count.
  - fft_1: Innovus's placement is the most congested of the set (19.8% H
    overflow after early global routing) and does not route cleanly.
    `check_drc` agrees: 88,313 violations on signal wires vs 560.
  - fft_a: a tie on violations, with 20% less wire.
  - `check_drc` also reports errors that involve no signal wire, which are
    the same with either placement: 1,407 on fft_1 in both runs. On fft_a,
    via1 cut shorts in the benchmark's own vdd/vss grid fill its 100,000
    limit, so its `check_drc` counts are not used.

### Against open-source placers (OpenROAD, DREAMPlace)

Innovus is one reference. Two academic placers give a second one, on the same 13 designs
and the same judge:

- **OpenROAD:** RePlAce-based global placement (`global_placement -routability_driven`),
  OpenDP legalization (`detailed_placement -pdn_aware`) and `improve_placement`. This is the
  OpenROAD-flow-scripts sequence, run in the `openroad/orfs:26Q4-712-g4106cd30f` image.
- **DREAMPlace:** commit 4adf954, built for CPU (`scripts/oss/Dockerfile.dreamplace`). It runs
  with the authors' own ISPD 2015 configs, with three changes:
  - CPU instead of GPU;
  - 6 threads;
  - its built-in detailed placer instead of NTUPlace3, a binary it does not ship.

  Its multi-threaded CPU run is not bit-reproducible: a second fft_a run moved HPWL by 0.1%.
  OpenROAD's runs are.

All three placers target the contest density limit. Each placed DEF is cut down to its
COMPONENTS (`scripts/oss/comp_only.py`), so Innovus reads every result on the same contest
floorplan. Innovus then runs the same `check_place` and early global routing as above.

| Design | Limit | Fences | Placer: eGR wire / viol | OpenROAD: eGR wire / viol | DREAMPlace: eGR wire / viol |
|---|---|---|---|---|---|
| des_perf_1 | 0.91 | – | 1,361,999 / 0 | failed to legalize | 1,307,171 (−4.0%) / 9,244 |
| fft_1 | 0.83 | – | 523,557 / 0 | 517,503 (−1.2%) / 810 | 504,733 (−3.6%) / 8,735 |
| fft_2 | 0.65 | – | 474,261 / 0 | 467,448 (−1.4%) / 542 | 479,896 (+1.2%) / 6,610 |
| fft_a | 0.50 | – | 857,878 / 0 | 772,372 (−10.0%) / 504 | 800,263 (−6.7%) / 2,150 |
| fft_b | 0.60 | – | 1,135,204 / 0 | 1,051,112 (−7.4%) / 518 | 1,046,142 (−7.8%) / 2,187 |
| matrix_mult_1 | 0.80 | – | 2,545,639 / 0 | 3,502,431 (+37.6%) / 3,140 ¹ | 2,429,659 (−4.6%) / 16,463 |
| matrix_mult_a | 0.60 | – | 3,926,752 / 0 | 3,658,815 (−6.8%) / 2,047 | 3,402,043 (−13.4%) / 10,223 |
| matrix_mult_b | 0.60 | 3 | 3,959,245 / 0 | 3,676,899 (−7.1%) / 2,194 | 3,724,464 (−5.9%) / 10,010 |
| edit_dist_a | 0.46 | 1 | 4,623,370 / 0 | failed to legalize | 4,680,217 (+1.2%) / 9,270 |
| des_perf_a | 0.43 | 4 | 2,630,655 / 0 | 2,631,940 (+0.0%) / 1,745 | 2,510,951 (−4.6%) / 7,613 |
| des_perf_b | 0.50 | 12 | 1,875,095 / 0 | 1,874,140 (−0.1%) / 1,794 | 2,021,945 (+7.8%) / 7,821 |
| pci_bridge32_b | 0.14 | 3 | 968,905 / 0 | 981,056 (+1.3%) / 405 | 802,597 (−17.2%) / 2,050 |
| pci_bridge32_a | 0.38 | 4 | 976,752 / 0 | 558,426 (−42.8%) / 675 | 567,580 (−41.9%) / 2,133 |

eGR wire is in µm, with the change against this placer in brackets. Viol counts the instances
`check_place` flags, leaving out the benchmark's own off-grid macros. ¹ legal only with a
10× wider search window (below). Full numbers, including overflow, HPWL, f_of, the violation
types and run times, are in [bench/ispd2015_oss.csv](bench/ispd2015_oss.csv).

- **On wire, this placer is not ahead of the academic placers:**
  - DREAMPlace has less wire on 10 of the 13 designs (3.6–13.4% less on the designs without
    fences, 42% less on pci_bridge32_a).
  - OpenROAD has less wire on 5 designs (7–43% less), is within 1.4% on 5 more, and has
    37.6% more on matrix_mult_1.
  - So most of the 2–41% gain over Innovus in the previous table comes from how Innovus's
    `place_design` treats these benchmarks, not from anything unique to this placer.
  - pci_bridge32_a is the clearest loss: both academic placers use 42% less wire than this
    placer, and they do it with little overflow (OpenROAD 1.9% / 2.8%, DREAMPlace 1.8% /
    2.5%). The spreading to the density limit described above is a real weakness.
- **On the contest rules, this placer is the only clean one.** It has 0 violations on every
  design. The academic placers' violations come in four kinds:
  - *Pin access:* M1 pins left under the metal2 power stripes. OpenROAD has 339–2,872 per
    design, DREAMPlace 1,779–10,105. Neither tool models the stripes (OpenROAD's
    `-pdn_aware` checks supply vias only).
  - *Edge spacing:* DREAMPlace has 1,623–6,721 on the four designs whose LEF has the rule.
    OpenROAD has none.
  - *Fences:* both put cells in the wrong fence or outside their own, on every fence design
    they placed. For OpenROAD this is 16–174 cells, for DREAMPlace 36–285.
  - *Overlaps or off the placement grid:* OpenROAD has 18–213 on fft_a, fft_b and the fence
    designs; DREAMPlace has 281 on matrix_mult_b and 2 on fft_a.
- **Legalization at high utilization:** OpenROAD's legalizer could not finish des_perf_1
  (91% full; 1,252–1,738 cells left illegal, depending on the setting) or edit_dist_a (1 cell left unplaced). It failed with the default legalizer,
  with `-use_diamond_legalizer`, and with that plus `-max_displacement {5000 1000}`. On
  matrix_mult_1 it succeeded only with the wide window, and that placement has 25.6% / 18.0%
  overflow.
- **Detailed routing (NanoRoute, as above,
  [bench/ispd2015_oss_routed.csv](bench/ispd2015_oss_routed.csv)):**

  | Design | Placer: wire / DRC | OpenROAD: wire / DRC | DREAMPlace: wire / DRC | Innovus: wire / DRC |
  |---|---|---|---|---|
  | fft_1 | 542,499 / **577** | 534,442 / 2,403 | 518,552 / 8,985 | 731,906 / 103,223 |
  | fft_a | 1,166,040 / 1,696 | **1,093,619 / 1,576** | 1,122,985 / 5,702 | 1,455,997 / 1,681 |

  - fft_1: the shorter wire of the other two placements does not survive routing cleanly.
    OpenROAD has 4× as many violations as this placer, and DREAMPlace 16×.
  - fft_a: OpenROAD's placement is better than this placer's on both counts: 6.2% less
    routed wire and 7% fewer violations.
- **Run time on one laptop (i7-9750H):**
  - this placer: 20–333 s for the whole run, on one thread;
  - OpenROAD: 21–648 s for global plus detailed placement, on 6 threads;
  - DREAMPlace: 10–200 s for the whole run, on 6 threads (CPU build; its GPU path was not
    used).

To reproduce (Docker; the benchmark directory as in `scripts/ispd_place.sh`):

```
scripts/oss/run_or.sh <bench> or_out 6                       # OpenROAD, Suite A
DPL_OPTS=-use_diamond_legalizer scripts/oss/run_or.sh <bench> or_out2 6 mgc_des_perf_1
docker build -t dreamplace-cpu:4adf954 -f scripts/oss/Dockerfile.dreamplace scripts/oss
scripts/oss/run_dp.sh <bench> dp_out 6                       # DREAMPlace, Suite A
python3 scripts/oss/comp_only.py or_out/mgc_fft_1.def fft_1_or.def   # then PL_MODE=eval
```

### Superblue

Two 28 nm designs from the same suite were placed and judged the same way, with
routing on metal2–7:

| Design | Cells | Limit | Innovus: wire / overflow H, V / hotspot | **Placer: wire / overflow H, V / hotspot** | Wire |
|---|---|---|---|---|---|
| superblue11_a | 925,616 | 0.65 | 52,850,100 / 1.1, 0.7 / 1,470 | 47,400,154 / 4.0, 3.3 / 20,097 | **−10.3%** |
| superblue16_a | 680,450 | 0.55 | 33,900,757 / 6.1, 1.5 / 3,084 | 33,044,600 / 7.8, 3.6 / 14,299 | **−2.5%** |

- **Less wire, much more congestion.** The placer's overflow is 1.3–5× higher
  and its hotspot score 5–14× higher. Wirelength alone does not make these
  placements better (see *Where the congestion comes from* below).
- **check_place:** both tools have the same 206 / 104 overlaps, all between
  the benchmark's fixed macros. The placer has one cell with a blocked pin on
  superblue11_a, Innovus none.
  - Pins here must also clear the short metal2 straps along the row edges and
    the macros' metal1 obstructions (`-pin_obs metal1 -pin_obs metal2`).
    Without that, 813 / 939 cells had pins Innovus could not reach.
  - The rows are half empty, so blocked cells go to the nearest free gap.
    46k–64k cells move, for under 0.3% HPWL.
- **Run time:** 1,297 / 1,617 s for the placer (three designs at once on the
  laptop), vs 6,692 / 7,882 s for Innovus.

**Where the congestion comes from (superblue16_a).** The placer's placement
does not use more wire in the congested direction: Innovus's eGR reports
15.5M µm of vertical net length for it vs 17.4M for Innovus. The demand is in
the wrong places:

- Most of the hotspot score (2,100–2,200 of it in every run) is one 140 µm
  channel between two pairs of tall macros, each with about 1,000 pins (on
  metal5, over the macro). The placer packs the cells those pins connect to
  into the channel at 48% density; Innovus leaves it at 13%. Innovus reports
  no hotspot there.
- In the second hotspot both placements are 50% full, but the placer's
  horizontal RUDY demand there is 63% higher (17.3 vs 10.6 µm/µm²).
- The macros cover 47% of the core and block only metal1, so the usable area
  is already 48% full against a 55% limit: there is little room to spread.

**What was tried** (superblue16_a, Innovus eGR on metal2–7):

| Run | Overflow H, V (%) | Wire (µm) | Hotspot total |
|---|---|---|---|
| Innovus `place_design` | 6.1, 1.5 | 33,900,757 | 3,084 |
| Placer | 8.0, 3.7 | 33,244,600 | 14,919 |
| Placer, target density 0.45 (below the usable fill: spread evenly) | 6.9, 3.7 | 31,829,043 | 13,025 |
| **Placer, `-inflate`** | **6.6, 3.4** | **32,046,097** | **13,082** |

- Cell inflation first made things worse: HPWL rose from 3.4e7 to 7.4e8 µm.
  Three fixes made it converge:
  - restart Nesterov (momentum and step length) after each inflation round,
    since the objective has changed;
  - cap the inflated cells at 90% of the target capacity, instead of 90% of
    the remaining slack (cells otherwise filled 99% of it and the overflow
    never came down);
  - keep the divergence and stall checks on during inflation.
- With that, `-inflate` is the best run on superblue16_a, but only a step:
  the macro channel stays the top hotspot, and the hotspot total is still 4×
  Innovus's. Giving inflation more room (95% or 100% of capacity) or giving
  it first to the most congested cells did not help.
- It does not carry over. On superblue11_a it made overflow worse (6.8, 6.2
  vs 4.0, 3.3) and on fft_a too (7.4 vs 6.4 H). Even spreading is not robust
  either: at density 0.40, superblue11_a ended with 84% more HPWL.
  The placer's default stays as in the table above.

The Innovus baseline needed one fix to be fair. read_def creates the fence
groups but matches none of their patterns (`h0b/*`), because the instance
names are flat (`h0b/x` is one escaped name). `place_design` then deletes the
empty groups and places the design without fences. `ispd_judge.tcl` fills the
groups by glob on the full names. Without this, Innovus's pci_bridge32_a used
9% less wire than with the fences.

What it took:

- **Pin access on a dense mesh:** a pin shape on a stripe's own layer is a
  short. A blocked cell is first fixed by re-placing it and its row neighbours
  in order: minimum displacement, by dynamic programming over sites
  (`-pin_repair_local`). On des_perf_1 (91% full), moving blocked cells to the
  nearest free gap instead added 33% HPWL and left 39 cells with no place.
- **Fence regions:** one density field per region, plus one for the rest, which
  sees the fences as blocked (as in DREAMPlace 3.0). Legalization and detailed
  placement keep each cell in its own area.
- **Global placement robustness:**
  - bins are never shorter than a row (finer bins stalled fft_2 at overflow
    0.11, with 30% more wire);
  - a stall check ends global placement when the overflow stops improving;
  - a divergence check rolls back to the best late snapshot. On
    superblue16_a the step blew up after overflow 0.13 (HPWL 3.0e7 → 6.6e8 µm).
- **Routing demand vs supply** (`-route_layers 2 5`): RUDY split into horizontal
  and vertical demand, against the tracks of each layer minus power wires,
  layer blockages and macro OBS.
  - `-route_derate 0.7` counts 70% of the tracks as supply.
  - At that setting, on fft_1 the report ranks Innovus's placement and the
    placer's the same way Innovus's global router does.
- **Congestion-driven spreading** (`-inflate`, RePlAce-style cell inflation by
  the bin's demand/supply ratio) is implemented, with an optimizer restart
  after each round. It helped on superblue16_a only (see *Superblue*) and is
  off by default.

## Method

**Global placement.** This follows ePlace/RePlAce. The cost is the
weighted-average (WA) wirelength plus λ times the electrostatic energy of the
cell density. The density field comes from Poisson's equation, solved with a
2-D DCT on a 128×128 bin grid.

- Filler cells take up the whitespace above the target density.
- Cells smaller than a bin are smoothed to bin size.
- γ follows the overflow schedule from RePlAce.
- λ grows by up to 1.1× per step, slowing when wirelength rises.
- The optimizer is Nesterov's method, with a Lipschitz step estimate checked by
  backtracking and the preconditioner `pins/γ + λ·area`.
- The start point is a bound-to-bound quadratic placement solved by conjugate
  gradients.
- The run stops at 10% overflow.

**Legalization.** Abacus: cells go in x order, each to the row segment where it
moves least after cluster merging. Positions snap to the site grid, and cells
take the row orientation (N/FS). Fixed cells (welltaps), placement blockages
and I/O pins cut the rows into segments.

**Pin access.** The floorplan has 22 vertical M3 power stripes. A cell is
illegal if one of its signal pins is fully covered across a stripe's width,
or if a pin on M2 has less than two wire widths outside a stripe (see
[Scan-chain reordering](#scan-chain-reordering)).
That rule reproduces exactly the 31 `check_place` violations Innovus reported
on an earlier run: all of them were RESETN/SETN pins of the async-reset
flip-flops. After legalization, about 60 cells move to the nearest clear spot, and
detailed placement and the legality check enforce the same rule.

**Detailed placement.** Each pass does two things, and keeps a change only if
weighted HPWL improves:

- moves each cell into a gap in its optimal region (the median box of its
  nets), or swaps it with a same-width cell there;
- tries every order of each window of 3 cells in a row.

This takes about 5% off the legalized HPWL.

**Timing-driven mode (`-td`).** The design is timed six times during global
placement, at overflows 0.79 to 0.15. Each time, the 10% of nets with the worst
slack get their weight multiplied by up to 1.9×.

## Timing model

sta-engine times the design using the slow-corner ASAP7 NLDM libraries and the
SDC in sta-engine's `bench/aes.sdc`. Each net gets estimates derived from the
placement, fitted to Innovus's pre-route extraction (SPEF) and delay
calculation (SDF) of two placements of the same design: one by Innovus, one by
this placer.

- **Wire capacitance:** `C = 0.0301·L + 0.0288·(p − 1)` fF, with L the
  rectilinear minimum spanning tree of the net's pins in µm and p pins. Fitted on
  either placement and tested on the other, it keeps R² ≥ 0.995 over 15.5k nets,
  and the total is within 3%.
- **Wire delay, driver to each sink:** `0.0137 · d · C` ps, with d the Manhattan
  distance in µm and C the net's wire plus pin capacitance. The slew at the sink
  is degraded by ln 9 times that delay. Fitted to the 43k interconnect delays in
  the Innovus placement's SDF (R² 0.80); R² 0.85 on this placer's placement.
- **Driver load (effective capacitance):** a cell driving a net sees a π load,
  half the wire cap at the driver and the rest behind the resistance of the mean
  driver-to-sink path (15.2 Ω/µm). sta-engine replaces the total load with
  `Ceff = C1 + C2·(1 − (1 − e^(−T/τ))/(T/τ))`, iterated with the cell's slew
  table (T the output ramp time, τ = R·C2).

How the model got there, measured as TNS of six placements against Innovus's
`time_design`:

| Placement | Innovus (ns) | HPWL caps, lumped load | MST caps + Ceff |
|---|---:|---:|---:|
| Innovus, timing-driven | −942 | −1,285 | −917 |
| Innovus, wirelength | −1,019 | −1,262 | −1,004 |
| This placer, wirelength d0.9 | −1,158 | −1,111 | −1,130 |
| This placer, timing-driven d0.9 (earlier build) | −1,213 | −1,064 | −1,041 |
| This placer, wirelength d1.0 | −1,339 | −1,256 | −1,231 |
| This placer, wirelength d0.8 | −1,635 | −1,156 | −1,187 |

The first model ranked Innovus's own placements worst; Innovus ranks them best.
The cause was the wire caps: the HPWL-based fit was 14% high on Innovus's
placement (50% high on nets with 20+ pins) and accurate on this placer's.
Innovus clusters the sinks of many-pin nets, so their routes are much shorter
than their bounding boxes; the spanning tree sees that and HPWL does not. With
MST caps and effective capacitance, the ranking matches Innovus except for two
neighbor swaps (Spearman 0.89), and four of the six TNS values are within 3%.

Earlier steps, for the record: without wire resistance the model found a
different worst path (−456 ps) from Innovus (−964 ps through two 130-pin,
340 µm nets); with the RC term it finds the same path. With wire caps only, the
timing-driven run made Innovus's result worse than the wirelength run (WNS
−1,359 ps, TNS −1,309 ns).

## Routing demand

`placer` reports RUDY routing demand after placement (and in `-eval`): each
net's wire spread over its bounding box, summed on bins of 4 rows. On this AES
floorplan (30% utilization) the peak is 13–16 µm of wire per µm² for every
placement, Innovus's and this placer's, against about 32 µm/µm² of M2–M7 track
supply before power stripes. Innovus's global routing reports no hotspots on any
of them. `-route_supply S` also reports the share of bins above S.

The same report was used to screen P&R trials of this design at densities 0.3–0.7
(peak 11.7–17.6 µm/µm²): none was congestion-limited.

## GPU global placement (CUDA)

`make GPU=1` adds a CUDA build of the Nesterov loop (`src/gp_gpu.cu`), in the
style of DREAMPlace. `-gpu` runs it in float and `-gpu_fp64` in double. The
algorithm is the same as on the CPU: same model, schedules, step estimate and
stop rule. The start point (B2B), fillers and density-grid setup stay on the
CPU, and so do legalization and detailed placement. The loop's arrays live on
the GPU; only the step length, HPWL and overflow come back each iteration.

| Step | GPU |
|---|---|
| WA wirelength gradient, HPWL | one warp per net (shuffle reductions), atomic adds into the cell gradient |
| density map | one thread per object, atomic adds into the bins |
| Poisson solve | the same DCT as dense matrix products, with cuBLAS GEMM |
| field gather, preconditioner, Nesterov update, clamping | one thread per object |
| step-length estimate, overflow | block reductions |

Two changes mattered for speed:

- **One warp per net** instead of one thread per net. The clock and reset nets
  (hundreds of pins) left one thread doing all the work.
- **Per-pin math in the working precision** instead of double. On a T4, fp64 runs
  at 1/32 the fp32 rate.

Together these cut the AES loop from 6.5 s to 0.7 s.

The measurements below ran on a free Colab Tesla T4 (CUDA 13.0). The CPU numbers
come from the same machine (2-core Xeon at 2.0 GHz, one thread).
`scripts/gpu_bench.sh` runs the whole set, and
[bench/gpu_t4.csv](bench/gpu_t4.csv) has every run. The synthetic designs come
from `scripts/gen_synth.py`: ASAP7 cells at 60% utilization, local nets of
2–5 pins plus a few nets of 20–60 pins. They measure speed only; they are not
real netlists.

**AES** (the public floorplan from the course flow: 12,069 cells, 12,113 nets,
128×128 bins, density 0.9):

| | Nesterov loop | Iterations | ms / iteration | Wirelength / density / DCT (s) | Final HPWL (µm), legal |
|---|---:|---:|---:|---|---:|
| CPU | 19.9 s | 942 | 21.1 | 3.67 / 3.98 / 10.73 | 149,988, yes |
| GPU fp32 | 0.77 s | 982 | 0.78 | 0.25 / 0.24 / 0.09 † | 150,921, yes |
| GPU fp64 | 2.34 s | 976 | 2.40 | 1.34 / 0.20 / 0.62 | 151,477, yes |

† From a separate run with `-profile`, which synchronizes after each step.

On this design the GPU loop is **26× faster**. The final HPWL (after
legalization and detailed placement) is 0.6% above the CPU's.

**Scaling** (synthetic designs; bins chosen automatically):

| Cells | Bins | GPU iterations | GPU loop | GPU ms / iter | CPU ms / iter | Speedup per iteration | Without the DCT |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 20,000 | 256×256 | 407 | 0.43 s | 1.06 | 101 | 95× | 22× |
| 50,000 | 256×256 | 414 | 0.66 s | 1.59 | 124 | 78× | 35× |
| 100,000 | 512×512 | 458 | 1.47 s | 3.21 | 881* | 274× | 44× |
| 200,000 | 512×512 | 533 | 2.77 s | 5.20 | 1,089* | 209× | 59× |
| 500,000 | 512×512 | 516 | 6.16 s | 11.9 | 1,321* | 111× | 58× |
| 1,000,000 | 512×512 | 530 | 12.7 s | 23.9 | 1,969* | 82× | 67× |

\* First 60 iterations only. A full CPU run at this size takes too long; the
first iterations also include setup, so the figure is slightly high.

At 20k and 50k cells, the final HPWL with the GPU is within 0.1% of the CPU
run: 300,304 vs 300,070 µm, and 1,071,890 vs 1,070,880 µm. Every GPU
placement above passes the placer's legality check.

How to read these numbers:

- **The DCT inflates the speedup.** On the CPU the DCT is a dense O(M³) matrix
  product. It is already half the CPU loop at 128 bins and most of it at 256
  and 512 bins. A fast
  O(M² log M) DCT on the CPU would shrink the gap. The "Without the DCT"
  column compares only the wirelength and density steps, which are the same
  algorithm on both: 22–35× up to 50k cells, 58–67× from 200k cells up.
- **The rest of the flow now dominates the run time.** At 1M cells the GPU
  loop takes 13 s, but the CPU B2B start takes about 320 s and detailed
  placement plus DEF output about 1,090 s. These are the next steps to move
  or speed up.
- **GPU runs are not bit-reproducible.** Atomic float adds change the summation
  order. Three fp32 runs on AES ended at 150,797–150,939 µm. The same CPU code
  also gives 149,988 µm on the Colab Xeon and 151,193 µm on a Mac, so
  differences under about 1% are noise. fp64 did not improve the result
  (151,477 µm) and is 3× slower, so fp32 is the default.
- **Not checked in Innovus.** These placements were not judged by Innovus:
  the P&R cluster was not reachable for this work. The AES numbers here use the
  placer's own HPWL and legality check, on a different (public) floorplan from
  the Innovus comparison above.

## Scan-chain reordering

Synthesis threads the scan flops into chains before anyone knows where they
will sit. After placement those chains zig-zag across the die. With
`-scandef`, the placer reads the scan DEF and handles this the way a P&R flow
does:

1. **Place without the scan wiring.** The flops' scan inputs and the
   scan-enable net are left out of placement, like Innovus
   `place_global_ignore_scan`. Pins left out are still checked for pin access.
2. **Reorder the chains after detailed placement.** It builds one short route
   through all reorderable flops of a partition (nearest neighbour, then 2-opt
   and or-opt). It cuts that route into pieces of the original chain lengths
   and gives each piece, in the better direction, to the chain whose scan-in
   and last flop it fits best. Then it improves each chain on its own.
   `-scan_within` keeps every flop in its own chain.
3. **Write the result.** `-scandef_out` writes the scan DEF for the new order.
   `-scan_eco` writes an Innovus script that reconnects scan inputs only
   (`disconnect_pin` / `connect_pin` on SI); logic is untouched. Each chain
   keeps its scan-in, its scan-out and its last flop, so the scan-out
   connection never changes.

The current order is read from the netlist (from each scan-in, follow the
net into the next flop's scan input), not from the scan DEF's file order.
`scripts/scan_check.py` does the same walk on any netlist: every chain must
reach its scan-out, and every flop must be visited once.

**Test design.** The same AES RTL as above, synthesized by Genus with scan
(synchronous reset, 8 chains): 2,987 scan flops, chains of 373–374, one
partition. Floorplan at 30% utilization. Innovus judged every case on the
same steps as the Results section. The full table is in
[bench/scan_aes.csv](bench/scan_aes.csv).

| Placement | Scan order | Routed wire (eGR, µm) | WNS (ps) | TNS (ns) | check_place |
|---|---|---:|---:|---:|---:|
| Innovus `place_design` (reorder on) | Innovus ¹ | 491,735 | −1,402 | −1,145 | 0 |
| This placer, scan nets in placement | Genus | 463,458 | −1,362 | −1,103 | 0 |
| This placer, scan ignored | Genus | 685,160 | −1,349 | −1,151 | 0 |
| This placer, scan ignored | **reordered, within chains** | 426,060 | −1,289 | −1,022 | 0 |
| This placer, scan ignored | **reordered, across chains** | **417,019** | **−1,289** | −1,024 | 0 |

¹ In this flow Innovus's scan reorder reported 0 floating scan bits and
changed nothing, both inside `place_design` and as `reorder_scan` on this
placer's placement. The same message is in the logs of the course flow's
scan runs. I did not find the cause.

What the numbers say:

- **Reordering is what makes ignoring scan pay off.** Left in Genus order,
  the scan-ignored placement routes 685k µm. Reordered, it routes 417k µm:
  39% less on the same placement. Scan wire alone, by the placer's hop
  distance, goes from 293,543 µm to 19,000 µm.
- **It beats keeping the scan nets in placement:** 10% less routed wire and
  7% better TNS. Compared with Innovus's placement of the same design, it has
  15% less routed wire and 11% better TNS.
- **Why timing improves too.** On these flops the scan output is QN, which
  also drives logic. Long scan wires load real paths.
- **Within vs across chains.** Moving flops between chains saves 2% more
  wire; timing is the same.
- **The measurement agrees with Innovus.** On one placement, Innovus reported
  the Genus-order scan wire as 287,567 µm and the placer 287,485 µm (0.03%).
- **Every rewired netlist passes the chain check:** Innovus applied the ECO
  and wrote the netlist, and `scan_check.py` found 8 complete chains with all
  2,987 flops.

**Pin access on scan flops.** The scan flop (SDFH) has D, SI and SE on M2,
and the first runs had 261 `check_place` pin-access violations. A pin on M2
under an M3 stripe is now blocked unless at least two wire widths of it are
uncovered, which is room for a via up. That rule matched all 393 violations on
two placements with no false alarms. The final placements have none.

### Sign-off of the reordered chains

Shorter scan wiring only counts if the chip still works and still tests. Each
netlist Innovus wrote after the rewiring went through four checks. The Genus
order went through the same checks as a control. Full numbers are in
[bench/scan_signoff_aes.csv](bench/scan_signoff_aes.csv).

| Check | Genus order | Reordered, across chains | Reordered, within chains |
|---|---|---|---|
| LEC vs original, scan enable = 0 (Conformal) | 3,027 / 3,027 equivalent | **3,027 / 3,027** | **3,027 / 3,027** |
| LEC vs original, no constraint | equivalent | 2,980 flops differ | 2,967 flops differ |
| Modus scan-chain trace | 8 chains, 2,987 bits | 8 chains, 2,987 bits | 8 chains, 2,987 bits |
| ATPG coverage, stuck-at / transition | 99.99% / 86.79% | 99.99% / 86.84% | 99.99% / 86.84% |
| Patterns (stuck-at + transition) | 324 + 673 | 322 + 671 | 322 + 676 |
| VCS serial-shift simulation | 997 / 997 pass, 0 miscompares | **993 / 993, 0** | **998 / 998, 0** |
| Hold-failing scan inputs after CTS | 1,825 | 2,404 | 2,461 |
| Hold cells added by Innovus's optimizer | 1,444 | 1,239 | 1,535 |
| Hold-failing scan inputs left by the optimizer | 0 | 2 (worst −17.7 ps) | 10 (worst −50.0 ps) |
| Hand-placed hold buffers (ECO) | 0 | 2 | 11 |
| Final hold violations / placement violations | 0 / 0 | **0 / 0** | **0 / 0** |

What each check shows:

- **LEC.** With scan enable tied to 0, the rewired netlist is logically
  identical to the original: same 40 outputs and 2,987 flops. Without the
  constraint, the flops whose scan input moved come out different, so the
  check does see the rewiring.
- **ATPG and simulation.** Modus rebuilt the test model from the rewired
  netlist and found 8 complete chains. Coverage is the same as the original.
  Every pattern was shifted through all chains in gate-level simulation, with
  zero miscompares.
- **Hold.** Shorter scan hops have less delay, so more scan-shift paths fail
  hold after the clock tree is built. Across-chain order still needs 14% fewer
  hold cells than the Genus order.
- **The optimizer left a few paths.** Innovus's hold fixer, run twice, left 2
  (across) and 10 (within) scan-shift paths. Its reason was "no legal
  location". Each one starts at a control flop (round counter, control
  register) that setup optimization had upsized, feeding a flop right next to
  it. A hold buffer placed by hand in front of each failing scan input fixed
  them, and placement stays legal.
- **Setup after all fixes:** −1 ps (Genus), −5 ps (across), −9 ps (within),
  with shift and capture both timed at 1 GHz.

Not covered: the hold check is after CTS, not after routing; pattern
simulation is zero-delay; the hold-buffer ECO netlists were not put back
through LEC and ATPG (the buffers only add delay on scan inputs); one design.

## Build and test

```bash
git clone --recursive https://github.com/kevinliu0402/placer
cd placer
make            # build/placer
make test       # unit tests on a small generated design (no external files)
make sanitize   # the same tests with ASan + UBSan
make GPU=1      # with the CUDA global placer (needs nvcc + cuBLAS; CUDA_ARCH=sm_75 by default)
scripts/fetch_asap7_lef.sh   # public ASAP7 LEFs into lef/
```

## Usage

```bash
build/placer -lef lef/asap7sc7p5t_28_R_4x_220121a.lef \
             -lef lef/asap7sc7p5t_28_L_4x_220121a.lef \
             -lef lef/asap7sc7p5t_28_SL_4x_220121a.lef \
             -def floorplan.def -out placed.def -density 0.9 -bins 128 -pin_obs M3

# timing report and timing-driven mode: add the netlist, libraries and SDC
build/placer ... -lib a.lib -lib b.lib ... -verilog design.v -top aes -sdc aes.sdc [-td]

# judge an existing placement (HPWL, legality, routing demand, timing;
# -path prints the worst path)
build/placer -lef ... -def floorplan.def -eval placed.def [timing options] [-path]
```

Timing-model options: `-rc_k K` (wire-delay coefficient, ps per µm·fF; 0 turns
wire delay off), `-r_per_um R` (Ω/µm for effective capacitance; 0 uses the
lumped load), `-route_supply S` (µm/µm² for the routing-demand report).
`-dump_nets FILE` writes each net's pins, HPWL and spanning-tree length.

`-gpu` runs global placement on the GPU (`make GPU=1` build), `-gpu_fp64` in
double. `-profile` prints the Nesterov loop's time split; `-max_iters N` caps
its iterations.

`-scandef F` reads scan chains: placement ignores the scan wiring
(`-scan_keep` keeps it), and the scan wire is reported. `-scan_reorder` (or
`-scan_within`) reorders the chains after placement; `-scandef_out` and
`-scan_eco` write the new scan DEF and the Innovus rewiring script.
`-scan_enable PORT` names the scan-enable port (default `scan_en`).

`-pin_obs LAYER` treats the special-net wires on LAYER as pin obstructions,
`-pin_obs_margin UM` keeps pins that far from them, and `-pin_repair_local`
fixes blocked pins by re-placing row neighbours first.
`-preroute_obs LAYER` treats them as placement blockages.

`-saif F` reads switching activity (SAIF; `-saif_scope tb/dut` picks the
instance, default the first with nets) and reports the switched wirelength
(toggle rate × HPWL). `-power` weights the nets by toggle rate during
placement (`-power_beta B`, `-power_wmax W`); see *Power-driven placement*.

`-route_layers LO HI` reports routing demand against track supply on metal
LO–HI (`-route_derate F`: share of the tracks counted). `-inflate` turns on cell
inflation from that map during global placement. `-fof` reports the ISPD 2015
density penalty with `-density` as the limit.

```bash
# ISPD 2015: place the Suite A designs, judge one in Innovus
scripts/ispd_place.sh ispd2015/ out/
PL_BENCH=ispd2015/mgc_fft_1 PL_TOP=fft PL_MODE=eval PL_DEF=out/mgc_fft_1.def PL_OUT=judge/ \
  innovus -stylus -no_gui -files scripts/ispd_judge.tcl
```

## Reproducing the Innovus comparison

The AES floorplan DEF and netlist are outputs of a course P&R flow and are not
in this repository. `scripts/ref.tcl` is the Innovus script:

- `PL_MODE=export` writes the floorplan DEF with nets;
- `PL_MODE=wl` or `PL_MODE=td` runs Innovus placement;
- `PL_MODE=eval PL_DEF=placed.def` judges a placement. It writes check_place,
  congestion, eGR wirelength, timing, SPEF and SDF.
- `PL_SAIF=act.saif PL_SAIF_SCOPE=tb/dut` adds a power report with that
  activity (`PL_SAIF2` a second one); `PL_CTS=1` also builds the clock tree,
  runs the post-CTS optimization and reports power again.

The fitting scripts used are `scripts/spef_fit.py`, `scripts/spef_elmore.py`
and `scripts/sdf_wire_fit.py`.

## Limits

- **Designs tested:** the course designs in ASAP7, the 13 ISPD 2015 Suite A
  designs (29k–155k cells, 65 nm) and two of its three superblue designs
  (0.7M–0.9M cells, 28 nm). superblue12 (1.3M cells) was not judged.
- **Superblue congestion:** less wire than Innovus but 1.3–5× its routing
  overflow. Cell inflation narrows the gap on superblue16_a only; nothing
  here keeps cells out of the channels between pin-heavy macros.
- **Fence regions:** spread to the density limit even when the area outside the
  fences is already over it, which costs wire (pci_bridge32_a). OpenROAD and DREAMPlace
  both place that design with 42% less wire. No GPU path for fences or inflation.
- **Wirelength against academic placers:** DREAMPlace finds less wire on 10 of the
  13 ISPD 2015 Suite A designs. This placer's gain over Innovus is not a gain over the
  state of the art; its advantage is legal, rule-clean placements.
- **Congestion-driven spreading:** reduces overflow on one of the three
  designs tried (superblue16_a), raises it on the other two.
- **Pin access:** only the stripe rules above (and the 0.2 µm margin on ISPD),
  fitted to Innovus's violations. No routing-track analysis.
- **Timing:** single corner, ideal clocks, no buffering or sizing. Placement
  does not change the netlist.
- **Power:** only signal-net wire is optimized, from one testbench's
  activity per design. After CTS the clock tree dominates, and Innovus's
  placements get cheaper clock trees; this placer does not model them.
- **Threads:** the CPU path is single-threaded. With `-gpu`, only the Nesterov
  loop runs on the GPU.
