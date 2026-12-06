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

}  // namespace pl
