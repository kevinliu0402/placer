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

double RouteMap::ratio(size_t k) const {
  auto r = [](double d, double s) { return s > 0 ? d / s : (d > 0 ? 1e3 : 0.0); };
  return std::max(r(dh[k], sh[k]), r(dv[k], sv[k]));
}

RouteMap route_map(const Db& db, double bin_um, int min_metal, int max_metal, int max_pins, double derate) {
  RouteMap m;
  const double u = double(db.dbu);
  const double x0 = db.core.xl / u, y0 = db.core.yl / u;
  const double W = (db.core.xh - db.core.xl) / u, H = (db.core.yh - db.core.yl) / u;
  m.bin_um = bin_um;
  // bins tile the core exactly (about bin_um on a side), so none is a sliver
  m.nx = std::max(1, int(std::lround(W / bin_um)));
  m.ny = std::max(1, int(std::lround(H / bin_um)));
  m.bw = W / m.nx;
  m.bh = H / m.ny;
  const double bw = m.bw, bh = m.bh;
  const size_t nb = size_t(m.nx) * size_t(m.ny);
  m.dh.assign(nb, 0.0);
  m.dv.assign(nb, 0.0);
  m.sh.assign(nb, 0.0);
  m.sv.assign(nb, 0.0);
  const double ba = bw * bh;
  // spread value v per um^2 over box [xl, xh] x [yl, yh] (um) into the bins
  auto spread = [&](std::vector<double>& t, double xl, double yl, double xh, double yh, double v) {
    int bx0 = std::clamp(int((xl - x0) / bw), 0, m.nx - 1), bx1 = std::clamp(int((xh - x0) / bw), 0, m.nx - 1);
    int by0 = std::clamp(int((yl - y0) / bh), 0, m.ny - 1), by1 = std::clamp(int((yh - y0) / bh), 0, m.ny - 1);
    for (int by = by0; by <= by1; ++by) {
      double oy = std::min(yh, y0 + (by + 1) * bh) - std::max(yl, y0 + by * bh);
      if (oy <= 0) continue;
      for (int bx = bx0; bx <= bx1; ++bx) {
        double ox = std::min(xh, x0 + (bx + 1) * bw) - std::max(xl, x0 + bx * bw);
        if (ox > 0) t[size_t(by) * size_t(m.nx) + size_t(bx)] += v * ox * oy / ba;
      }
    }
  };
  // supply: per layer, free area share / pitch
  std::vector<double> blocked(nb);
  for (const Db::RouteLayer& l : db.route_layers) {
    if (l.metal < min_metal || l.metal > max_metal) continue;
    std::fill(blocked.begin(), blocked.end(), 0.0);
    for (const auto& [mt, r] : db.route_obs)
      if (mt == l.metal) spread(blocked, r.xl / u, r.yl / u, r.xh / u, r.yh / u, 1.0);
    std::vector<double>& s = l.horizontal ? m.sh : m.sv;
    for (size_t k = 0; k < nb; ++k)
      if (blocked[k] < 0.999) s[k] += derate * (1.0 - blocked[k]) / (l.pitch / u);
  }
  // demand
  const double min_side = db.row_h / u;
  for (const Net& n : db.nets) {
    if (n.pins.size() < 2 || int(n.pins.size()) > max_pins) continue;
    double xl = 1e300, xh = -1e300, yl = 1e300, yh = -1e300;
    for (int p : n.pins) {
      double x = db.pin_x(db.pins[size_t(p)]) / u, y = db.pin_y(db.pins[size_t(p)]) / u;
      xl = std::min(xl, x), xh = std::max(xh, x), yl = std::min(yl, y), yh = std::max(yh, y);
    }
    double w = xh - xl, h = yh - yl;
    double bw = std::max(w, min_side), bh = std::max(h, min_side);
    double cx = 0.5 * (xl + xh), cy = 0.5 * (yl + yh);
    double bxl = cx - bw / 2, bxh = cx + bw / 2, byl = cy - bh / 2, byh = cy + bh / 2;
    spread(m.dh, bxl, byl, bxh, byh, w / (bw * bh));
    spread(m.dv, bxl, byl, bxh, byh, h / (bw * bh));
  }
  // statistics over the bins that have tracks in that direction (fully
  // blocked bins, e.g. under macros, are left out as in Innovus' report)
  size_t oh = 0, ov = 0, nh = 0, nv = 0;
  double ex = 0, dt = 0;
  for (size_t k = 0; k < nb; ++k) {
    if (m.sh[k] > 0) {
      ++nh;
      oh += m.dh[k] > m.sh[k];
      ex += std::max(0.0, m.dh[k] - m.sh[k]);
      dt += m.dh[k];
      m.peak = std::max(m.peak, m.dh[k] / m.sh[k]);
    }
    if (m.sv[k] > 0) {
      ++nv;
      ov += m.dv[k] > m.sv[k];
      ex += std::max(0.0, m.dv[k] - m.sv[k]);
      dt += m.dv[k];
      m.peak = std::max(m.peak, m.dv[k] / m.sv[k]);
    }
  }
  m.over_h = nh ? double(oh) / double(nh) : 0;
  m.over_v = nv ? double(ov) / double(nv) : 0;
  m.excess = dt > 0 ? ex / dt : 0;
  return m;
}

double density_overflow(const Db& db, double limit) {
  const double bin = 8 * db.row_h;
  const int nx = std::max(1, int(std::ceil(db.core.w() / bin))), ny = std::max(1, int(std::ceil(db.core.h() / bin)));
  const size_t nb = size_t(nx) * size_t(ny);
  std::vector<double> mov(nb, 0.0), fixed(nb, 0.0), lim(nb, limit);
  auto add = [&](std::vector<double>& t, double xl, double yl, double xh, double yh, double v) {
    int bx0 = std::clamp(int((xl - db.core.xl) / bin), 0, nx - 1), bx1 = std::clamp(int((xh - db.core.xl) / bin), 0, nx - 1);
    int by0 = std::clamp(int((yl - db.core.yl) / bin), 0, ny - 1), by1 = std::clamp(int((yh - db.core.yl) / bin), 0, ny - 1);
    for (int by = by0; by <= by1; ++by) {
      double oy = std::min(yh, db.core.yl + (by + 1) * bin) - std::max(yl, db.core.yl + by * bin);
      if (oy <= 0) continue;
      for (int bx = bx0; bx <= bx1; ++bx) {
        double ox = std::min(xh, db.core.xl + (bx + 1) * bin) - std::max(xl, db.core.xl + bx * bin);
        if (ox > 0) t[size_t(by) * size_t(nx) + size_t(bx)] += v * ox * oy;
      }
    }
  };
  double total = 0;
  std::vector<double> rmov(db.regions.size(), 0.0), rarea(db.regions.size(), 0.0);
  for (const Cell& c : db.cells) {
    if (c.w <= 0 || c.h <= 0) continue;
    if (c.fixed) {
      add(fixed, std::max(c.x, db.core.xl), std::max(c.y, db.core.yl), std::min(c.x + c.w, db.core.xh),
          std::min(c.y + c.h, db.core.yh), 1.0);
    } else {
      add(mov, c.x, c.y, c.x + c.w, c.y + c.h, 1.0);
      total += c.w * c.h;
      if (c.region >= 0) rmov[size_t(c.region)] += c.w * c.h;
    }
  }
  for (size_t r = 0; r < db.regions.size(); ++r) {
    for (const Rect& q : db.regions[r].rects) rarea[r] += q.w() * q.h();
    double util = rarea[r] > 0 ? rmov[r] / rarea[r] : 0;
    if (util <= limit) continue;
    std::vector<double> in(nb, 0.0);
    for (const Rect& q : db.regions[r].rects) add(in, q.xl, q.yl, q.xh, q.yh, 1.0);
    for (size_t k = 0; k < nb; ++k)
      if (in[k] > 0) lim[k] = std::max(lim[k], util);
  }
  double over = 0;
  for (int by = 0; by < ny; ++by)
    for (int bx = 0; bx < nx; ++bx) {
      size_t k = size_t(by) * size_t(nx) + size_t(bx);
      double area = (std::min(db.core.xh, db.core.xl + (bx + 1) * bin) - (db.core.xl + bx * bin)) *
                    (std::min(db.core.yh, db.core.yl + (by + 1) * bin) - (db.core.yl + by * bin));
      over += std::max(0.0, mov[k] - lim[k] * std::max(0.0, area - fixed[k]));
    }
  return total > 0 ? over / total : 0;
}

}  // namespace pl
