// Timing of a placement with sta-engine, and timing-driven net weights.
//
// Each net gets a wire capacitance from its minimum-spanning-tree length and
// pin count (see wire_cap) at the current cell positions; sta-engine then times the design
// (NLDM, ideal clocks). Each driver-to-sink connection gets a wire delay
// k_rc * d * C (d the Manhattan distance in um, C the net's wire plus pin
// capacitance in fF; k_rc calibrated to Innovus's interconnect delays), and
// the slew at the sink is degraded by ln(9) times that delay. The netlist is the same synthesized Verilog the DEF was made from;
// instances and ports are matched by name.
//
// Net weighting (as in RePlAce's timing-driven mode): the 10% of nets with the
// worst setup slack get their weight multiplied by 1 + (w_max - 1) * c, where
// c in (0, 1] grows with how close the net's slack is to the WNS.
#pragma once
#include <memory>
#include <string>
#include <vector>

#include "db.h"
#include "liberty.h"
#include "sdc.h"
#include "sta.h"
#include "verilog.h"

namespace pl {

struct TimingSetup {
  std::vector<std::string> libs;
  std::string verilog, top, sdc;
  double cap_per_um = 0;  // k of the wire-cap model; 0 = calibrated default
  double rc_k = -1;       // ps per (um * fF) of the wire-delay model; <0 = calibrated default, 0 = off
  double r_per_um = -1;   // ohm/um for effective-capacitance driver loads; <0 = default, 0 = lumped load
};

struct TimingSummary {
  double wns = 0, tns = 0;  // setup, ps
  int violating = 0;
  int reweighted = 0;
};

class TimingModel {
 public:
  TimingModel(const TimingSetup& s, const Db& db);
  TimingSummary analyze(const Db& db);
  TimingSummary update_net_weights(Db& db, double worst_fraction = 0.10, double max_weight = 1.9);
  double cap_per_um() const { return cap_per_um_; }
  double wire_cap(int pins, double mst_um) const;  // fF
  // The worst setup path of the last analyze(), one line per stage.
  std::string worst_path() const;
  // Slack of the worst setup path through any pin of each Db net (NaN if untimed).
  const std::vector<double>& net_slack() const { return net_slack_; }

 private:
  sta::Library lib_;
  std::unique_ptr<sta::Netlist> nl_;
  std::unique_ptr<sta::Sdc> sdc_;
  std::unique_ptr<sta::Timer> timer_;
  double cap_per_um_ = 0;
  double rc_k_ = 0;
  double r_per_um_ = 0;
  std::vector<int> v_pin_;                  // sta vertex -> Db pin (-1: none)
  std::vector<int> sta_net_db_;            // sta net -> Db net (-1: none)
  std::vector<std::vector<int>> db_net_v_;  // Db net -> sta vertices
  std::vector<double> net_slack_;
};

}  // namespace pl
