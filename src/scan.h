// Scan chains: read a scan DEF, measure the scan wiring of a placement and
// reorder the chains after placement.
//
// A scan chain threads flip-flops one after another: the chain's scan-in
// drives the first flop's scan input, each flop's scan output drives the next
// flop's scan input, and the last flop drives the scan-out. Synthesis picks
// the order before placement, so after placement the chain zig-zags across the
// die. Reordering keeps every cell where it is and re-threads the chain so
// each hop is short.
#pragma once
#include <string>
#include <vector>

#include "db.h"

namespace pl {

struct ScanFlop {
  std::string comp, in_pin, out_pin;  // component name (escaped as in the DEF), scan in / out pin
};

struct ScanChain {
  std::string name, partition;
  int maxbits = -1;
  std::string start_comp, start_pin;  // start_comp "PIN" for a top-level port
  std::string stop_comp, stop_pin;
  std::vector<ScanFlop> floating;              // reorderable, in file order
  std::vector<std::vector<ScanFlop>> ordered;  // ORDERED groups (kept as rigid blocks)
};

struct ScanDef {
  std::string design;
  std::vector<ScanChain> chains;
};

ScanDef read_scandef(const std::string& text, const std::string& file = "<scandef>");
std::string write_scandef(const ScanDef& s);

// One chain as a sequence of cells, in stitch order. Each element is a rigid
// block of one or more flops (an ORDERED group is one block).
struct ChainOrder {
  int chain = -1;                         // index into ScanDef::chains
  std::vector<std::vector<int>> blocks;   // indices into Scan::flops
};

struct Scan {
  ScanDef def;
  struct Flop {
    int cell = -1;
    double in_dx = 0, in_dy = 0, out_dx = 0, out_dy = 0;  // pin offsets, orientation N, DBU
    ScanFlop names;
  };
  std::vector<Flop> flops;
  struct End {  // chain start or stop: a port (fixed point) or a cell pin
    int cell = -1;
    double dx = 0, dy = 0;
  };
  std::vector<End> start, stop;     // per chain
  std::vector<ChainOrder> order;    // current order, per chain

  // Distance (DBU, Manhattan) of every hop of chain k in the current order,
  // from the chain start to the chain stop.
  double chain_length(const Db& db, int k) const;
  double total_length(const Db& db) const;
};

// Links the scan DEF to the placement database. The current order is the
// stitch order found in the netlist (def nets): from each chain's start,
// follow the net to the next flop's scan input. If the netlist does not have
// the scan nets, the scan DEF's file order is used.
Scan build_scan(const Lef& lef, const Def& def, const Db& db, ScanDef sd);

// The (component, pin) pairs and nets placement should ignore, like Innovus
// place_global_ignore_scan: every flop's scan input, and nets that only feed
// scan inputs or scan enables (the scan-enable net, named by its port).
struct ScanIgnore {
  std::vector<std::pair<std::string, std::string>> pins;
  std::vector<std::string> nets;
};
ScanIgnore scan_ignore(const Def& def, ScanDef sd, const std::string& scan_enable_port);

// Scan DEF names are plain ("r[3]"); DEF names escape brackets ("r\\[3\\]").
// Rewrites the scan DEF's component names to the DEF's spelling.
void match_names(ScanDef& sd, const Def& def);

struct ReorderOptions {
  bool across_chains = true;  // flops may move between chains of one partition (chain lengths kept)
  bool verbose = true;
};
struct ReorderResult {
  double before = 0, after = 0;  // total scan length, DBU
  int moved_between_chains = 0;
  double seconds = 0;
};
// Each chain keeps its start, its stop and its last block (the block that
// drives the stop), so the scan-out connection does not change. With
// across_chains, the other blocks of a partition are shared out again with
// every chain keeping its length.
ReorderResult reorder_scan(const Db& db, Scan& scan, ReorderOptions opt = {});

// Scan DEF for the current order (every block written as FLOATING, ORDERED
// groups kept), and an Innovus (Stylus) script that rewires the scan inputs to
// the current order: each scan input is disconnected and connected to the net
// of its new predecessor's scan output. net_of maps "comp/pin" to the net.
std::string scandef_for_order(const Scan& scan);
std::string innovus_eco(const Def& def, const Scan& scan);

}  // namespace pl
