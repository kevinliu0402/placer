# systolic_mac

An 8×8 output-stationary systolic array, written as a second test design for
the placer. It computes C = A × B for A (8 × K) and B (K × 8), with signed
8-bit operands and 24-bit accumulators.

- `rtl/systolic_mac.v`: the array, input skew registers, and a registered
  read port (`rd_addr = i * 8 + j`).
- `rtl/mac_pe.v`: one processing element. Operands move one PE per cycle
  (A east, B south). The product is registered, then accumulated
  (two-stage MAC). `clear` zeroes all accumulators.
- `tb/tb_systolic_mac.sv`: self-checking testbench. It computes C itself and
  checks every element.
  - Corner tiles: K = 1 and K = 256, all −128, −128 × 127, alternating
    extremes, and zeros.
  - 200 random tiles with K from 1 to 64, half of them with idle cycles in the
    input stream (with garbage data that must be ignored).
  - A reset in the middle of a tile.

## Checks

| Check | Result |
|---|---|
| RTL simulation (Icarus Verilog) | 13,248 checks, 0 mismatches |
| Gate-level simulation of the Genus netlist (VCS, ASAP7 cell models, zero delay; `+define+GATE`) | 13,248 checks, 0 mismatches |
| Verilator `-Wall` lint | clean |
| Broken copies the testbench must catch: valid ignored, skew off by one, unsigned multiply | all 3 caught |

```bash
iverilog -g2012 -o sim tb/tb_systolic_mac.sv rtl/systolic_mac.v rtl/mac_pe.v && vvp sim
```

For power analysis, VCS can run the testbench on the netlist at 1 GHz and
write the DUT's toggle counts: `+define+GATE +define+SAIF=\"act.saif\"
+define+HALF_PERIOD=0.5`.

Synthesized with Genus in ASAP7 at 1 GHz: 28,965 cells to place, timing met in
synthesis. Placement results are in the top-level README ("More designs").
