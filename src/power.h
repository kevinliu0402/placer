// Power-driven placement: switching activity from a SAIF file, and net
// weights that make the placer shorten the nets that toggle most.
//
// A net's dynamic power is a * C * Vdd^2 * f, and placement only changes the
// wire part of C, which grows with the net's length. So the switching power of
// the wires is proportional to sum over nets of (toggle rate * length), and a
// placer that minimizes weighted wirelength minimizes it when each net's weight
// is its toggle rate. Pure toggle-rate weights would let quiet nets (resets,
// mode bits) stretch freely, so the weight blends the two:
//
//   w = (1 - beta) + beta * rate / mean_rate,   capped at w_max
//
// beta = 0 is plain wirelength, beta = 1 is wire switching power. Clock nets
// keep weight 1: clock tree synthesis replaces them after placement.
#pragma once
#include <string>
#include <unordered_map>
#include <vector>

#include "db.h"
#include "lefdef.h"

namespace pl {

struct Activity {
  double duration = 0;  // simulated time, ns
  // toggle count of each net, keyed by its name relative to the scope
  // instance with escapes removed ("a_col\[3\]" -> "a_col[3]"; hierarchy "u/n")
  std::unordered_map<std::string, double> toggles;
  double rate(const std::string& net) const;  // toggles per ns, -1 if the net is not in the file
};

// Reads the NET toggle counts (TC) under the instance `scope` ("tb/dut", '/'
// or '.' separated). With an empty scope: the first instance that has nets.
Activity read_saif(const std::string& text, const std::string& scope = "", const std::string& file = "<saif>");

struct PowerWeights {
  int matched = 0, missing = 0, clock = 0;  // nets with activity, without, and clock nets left at 1
  double mean_rate = 0;                     // toggles per ns over the matched non-clock nets
  double max_weight = 0;
  std::vector<double> rate;  // per Db net, toggles per ns (0 for missing and clock nets)
};

// Nets connected to a LEF pin with USE CLOCK.
std::vector<bool> clock_nets(const Db& db, const Lef& lef, const Def& def);

// Sets Net::weight from the activity as described above.
PowerWeights set_power_weights(Db& db, const Lef& lef, const Def& def, const Activity& act, double beta = 0.5,
                               double w_max = 4.0);

// sum over nets of rate * HPWL, in toggles/ns * um: proportional to the wire
// switching power. Uses PowerWeights::rate.
double switched_wirelength(const Db& db, const std::vector<double>& rate);

}  // namespace pl
