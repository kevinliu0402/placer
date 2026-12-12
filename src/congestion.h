// Routing-demand estimate of a placement: RUDY (Spindler & Johannes, DATE 2007).
// Each net spreads its wire, estimated as its bounding-box half perimeter, evenly over
// its bounding box; the demand of a bin is the sum over the nets that cover it, in um of
// wire per um^2. Nets with more than max_pins pins (clock, reset) are left out: they are
// routed or buffered separately.
#pragma once
#include <vector>

#include "db.h"

namespace pl {

struct CongestionMap {
  int nx = 0, ny = 0;
  double bin_um = 0;
  std::vector<double> demand;  // um / um^2, row-major (y * nx + x)
  double peak = 0, p99 = 0, mean = 0;
  // Share of bins whose demand exceeds `supply` (um / um^2), if supply > 0.
  double over = 0;
};

CongestionMap rudy(const Db& db, double bin_um, double supply = 0, int max_pins = 500);

// Routing demand against supply, per direction. Demand is RUDY split by
// direction: a net's horizontal wire (its box width) spread over its box gives
// 1/h um of horizontal wire per um^2, and 1/w vertical. Supply per bin and
// direction is the track density 1/pitch of each routing layer of that
// direction in [min_metal, max_metal], times the share of the bin that the
// layer's obstructions (power wires, blockages, macro OBS) leave free, times
// derate (the share of tracks a router can use; pin access and vias take the rest).
struct RouteMap {
  int nx = 0, ny = 0;
  double bin_um = 0, bw = 0, bh = 0;    // nominal and actual bin size, um
  std::vector<double> dh, dv, sh, sv;  // um / um^2, row-major
  double ratio(size_t k) const;        // max of demand / supply over the two directions
  // over bins with supply in that direction (fully blocked bins left out):
  double over_h = 0, over_v = 0;       // share of bins whose demand exceeds supply
  double excess = 0;                   // sum of max(0, d - s) over bins and directions / total demand
  double peak = 0;                     // largest demand / supply
};

RouteMap route_map(const Db& db, double bin_um, int min_metal, int max_metal, int max_pins = 500, double derate = 1.0);

// The ISPD 2015 contest's density penalty: bins of 8 x 8 row heights; in each,
// the movable cell area above limit x free area (bin minus fixed cells and
// blockages) is overflow; f_of = total overflow / total movable cell area. In
// bins inside a fence region the limit is at least the region's utilization.
double density_overflow(const Db& db, double limit);

}  // namespace pl
