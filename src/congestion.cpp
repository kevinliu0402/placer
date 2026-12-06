#include "congestion.h"

#include <algorithm>
#include <cmath>

namespace pl {

CongestionMap rudy(const Db& db, double bin_um, double supply, int max_pins) {
  CongestionMap m;
  const double u = double(db.dbu);
  const double x0 = db.core.xl / u, y0 = db.core.yl / u;
  const double W = (db.core.xh - db.core.xl) / u, H = (db.core.yh - db.core.yl) / u;
  m.bin_um = bin_um;
  m.nx = std::max(1, int(std::ceil(W / bin_um)));
  m.ny = std::max(1, int(std::ceil(H / bin_um)));
  m.demand.assign(size_t(m.nx) * size_t(m.ny), 0.0);
  const double min_side = db.row_h / u;  // a net is at least one row high/wide
  for (const Net& n : db.nets) {
    if (n.pins.size() < 2 || int(n.pins.size()) > max_pins) continue;
    double xl = 1e300, xh = -1e300, yl = 1e300, yh = -1e300;
    for (int p : n.pins) {
      double x = db.pin_x(db.pins[size_t(p)]) / u, y = db.pin_y(db.pins[size_t(p)]) / u;
      xl = std::min(xl, x), xh = std::max(xh, x), yl = std::min(yl, y), yh = std::max(yh, y);
    }
    double w = xh - xl, h = yh - yl;
    double wire = w + h;
    if (w < min_side) {
      double c = 0.5 * (xl + xh);
      xl = c - min_side / 2, xh = c + min_side / 2, w = min_side;
    }
    if (h < min_side) {
      double c = 0.5 * (yl + yh);
      yl = c - min_side / 2, yh = c + min_side / 2, h = min_side;
    }
    double d = std::max(wire, min_side) / (w * h);  // um of wire per um^2 over the box
    int bx0 = std::clamp(int((xl - x0) / bin_um), 0, m.nx - 1), bx1 = std::clamp(int((xh - x0) / bin_um), 0, m.nx - 1);
    int by0 = std::clamp(int((yl - y0) / bin_um), 0, m.ny - 1), by1 = std::clamp(int((yh - y0) / bin_um), 0, m.ny - 1);
    for (int by = by0; by <= by1; ++by) {
      double oy = std::min(yh, y0 + (by + 1) * bin_um) - std::max(yl, y0 + by * bin_um);
      if (oy <= 0) continue;
      for (int bx = bx0; bx <= bx1; ++bx) {
        double ox = std::min(xh, x0 + (bx + 1) * bin_um) - std::max(xl, x0 + bx * bin_um);
        if (ox <= 0) continue;
        m.demand[size_t(by) * size_t(m.nx) + size_t(bx)] += d * ox * oy / (bin_um * bin_um);
      }
    }
  }
  std::vector<double> s = m.demand;
  std::sort(s.begin(), s.end());
  m.peak = s.back();
  m.p99 = s[std::min(s.size() - 1, size_t(0.99 * double(s.size())))];
  double sum = 0;
  for (double v : s) sum += v;
  m.mean = sum / double(s.size());
  if (supply > 0) {
    size_t over = 0;
    for (double v : s) over += v > supply;
    m.over = double(over) / double(s.size());
  }
  return m;
}

}  // namespace pl
