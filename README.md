# placer

An analytical standard-cell placer in C++17: global placement, legalization
and detailed placement. It reads LEF/DEF and writes the placed DEF.
It was tested on an AES core in 4x-scaled ASAP7 (15,468 movable cells, 15,512
nets). Cadence Innovus judged its output against Innovus's own `place_design`
on the same floorplan.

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
illegal if one of its signal pins is fully covered across a stripe's width.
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

`-pin_obs LAYER` treats the special-net wires on LAYER as pin obstructions.
`-preroute_obs LAYER` treats them as placement blockages.

## Reproducing the Innovus comparison

The AES floorplan DEF and netlist are outputs of a course P&R flow and are not
in this repository. `scripts/ref.tcl` is the Innovus script:

- `PL_MODE=export` writes the floorplan DEF with nets;
- `PL_MODE=wl` or `PL_MODE=td` runs Innovus placement;
- `PL_MODE=eval PL_DEF=placed.def` judges a placement. It writes check_place,
  congestion, eGR wirelength, timing, SPEF and SDF.

The fitting scripts used are `scripts/spef_fit.py`, `scripts/spef_elmore.py`
and `scripts/sdf_wire_fit.py`.

## Limits

- **Design tested:** one design at low utilization (30%). No congestion-driven
  spreading (cell inflation) and no macros.
- **Pin access:** only the full-span-on-stripe rule above. No routing-track or
  via-access analysis.
- **Timing:** single corner, ideal clocks, no buffering or sizing. Placement
  does not change the netlist.
- **Threads:** the CPU path is single-threaded. With `-gpu`, only the Nesterov
  loop runs on the GPU.
