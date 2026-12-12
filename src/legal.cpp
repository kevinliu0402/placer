#include "legal.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <unordered_set>

namespace pl {

namespace {

struct Cluster {
  double x = 0, e = 0, q = 0, w = 0;
};

struct Seg {
  int row = -1, region = -1;
  double xl = 0, xh = 0, used = 0;
  std::vector<Cluster> cl;
  std::vector<int> cells;  // in x order (Abacus: in insertion order, which is x order)
};

double snap(double x, double x0, double sw) { return x0 + std::round((x - x0) / sw) * sw; }

double place_in(const Seg& s, double x, double x0, double sw, double w) {
  return std::max(s.xl, std::min(s.xh - w, snap(x, x0, sw)));
}

std::vector<Seg> make_segs(const Db& db, std::vector<std::vector<int>>& row_segs) {
  std::vector<Seg> segs;
  row_segs.assign(db.rows.size(), {});
  for (size_t r = 0; r < db.rows.size(); ++r)
    for (const Segment& s : db.rows[r].segs) {
      Seg g;
      g.row = int(r);
      g.region = s.region;
      g.xl = s.xl;
      g.xh = s.xh;
      row_segs[r].push_back(int(segs.size()));
      segs.push_back(g);
    }
  return segs;
}

int nearest_row(const Db& db, double y) {
  // rows sorted by y
  auto it = std::lower_bound(db.rows.begin(), db.rows.end(), y, [](const Row& r, double v) { return r.y < v; });
  int k = int(it - db.rows.begin());
  if (k >= int(db.rows.size())) k = int(db.rows.size()) - 1;
  if (k > 0 && std::abs(db.rows[size_t(k - 1)].y - y) < std::abs(db.rows[size_t(k)].y - y)) --k;
  return k;
}

// Widens every cell by its edge padding (see edge_pads) for the lifetime of
// the object: x moves left by the left pad and pin offsets move right, so
// absolute pin positions do not change.
struct Padded {
  Db& db;
  std::vector<double> pl, pr;
  bool any = false;
  explicit Padded(Db& d) : db(d) {
    edge_pads(db, pl, pr);
    for (size_t k = 0; k < pl.size(); ++k) any = any || pl[k] > 0 || pr[k] > 0;
    if (any) shift(1);
  }
  ~Padded() {
    if (any) shift(-1);
  }
  void shift(double s) {
    for (size_t k = 0; k < db.cells.size(); ++k) {
      if (pl[k] == 0 && pr[k] == 0) continue;
      Cell& c = db.cells[k];
      c.x -= s * pl[k];
      c.w += s * (pl[k] + pr[k]);
      auto move_pin = [&](Pin& p) {
        p.dx += s * pl[k];
        for (auto& [a, b] : p.xspans) a += s * pl[k], b += s * pl[k];
        for (Pin::Shape& sh : p.shapes) sh.xl += s * pl[k], sh.xh += s * pl[k];
      };
      for (int p : db.cell_pins[k]) move_pin(db.pins[size_t(p)]);
      if (k < db.cell_unrouted.size())
        for (int p : db.cell_unrouted[k]) move_pin(db.unrouted_pins[size_t(p)]);
    }
  }
};

}  // namespace

// ------------------------------------------------------------------ Abacus

LegalResult legalize(Db& db) {
  auto t0 = std::chrono::steady_clock::now();
  Padded padded(db);
  LegalResult res;
  std::vector<std::vector<int>> row_segs;
  std::vector<Seg> segs = make_segs(db, row_segs);
  std::vector<int> order = db.movable;
  std::vector<double> gx(db.cells.size()), gy(db.cells.size());
  for (int c : order) {
    gx[size_t(c)] = db.cells[size_t(c)].x;
    gy[size_t(c)] = db.cells[size_t(c)].y;
  }
  std::sort(order.begin(), order.end(), [&](int a, int b) { return gx[size_t(a)] < gx[size_t(b)]; });
  std::vector<int> cell_seg(db.cells.size(), -1);

  const double sw = db.site_w;
  // Position the cell would get in segment s (Abacus "PlaceRow" on a copy of the last clusters).
  auto trial = [&](const Seg& s, double x, double w, double x0) {
    double e = 1, q = x, cw = w;
    double cx = place_in(s, q / e, x0, sw, cw);
    int k = int(s.cl.size()) - 1;
    while (k >= 0 && s.cl[size_t(k)].x + s.cl[size_t(k)].w > cx) {
      const Cluster& p = s.cl[size_t(k)];
      q = p.q + q - e * p.w;
      e = p.e + e;
      cw = p.w + cw;
      cx = place_in(s, q / e, x0, sw, cw);
      --k;
    }
    return cx + cw - w;
  };
  auto commit = [&](Seg& s, int cell, double x, double w, double x0) {
    Cluster c;
    c.e = 1;
    c.q = x;
    c.w = w;
    c.x = place_in(s, c.q / c.e, x0, sw, c.w);
    while (!s.cl.empty() && s.cl.back().x + s.cl.back().w > c.x) {
      Cluster p = s.cl.back();
      s.cl.pop_back();
      p.q = p.q + c.q - c.e * p.w;
      p.e += c.e;
      p.w += c.w;
      c = p;
      c.x = place_in(s, c.q / c.e, x0, sw, c.w);
    }
    s.cl.push_back(c);
    s.cells.push_back(cell);
    s.used += w;
  };

  for (int c : order) {
    const Cell& cell = db.cells[size_t(c)];
    double tx = gx[size_t(c)], ty = gy[size_t(c)];
    int r0 = nearest_row(db, ty);
    double best = 1e300;
    int best_seg = -1;
    for (int d = 0; d < int(db.rows.size()); ++d) {
      bool any = false;
      for (int sgn : {-1, 1}) {
        if (d == 0 && sgn == 1) continue;
        int r = r0 + sgn * d;
        if (r < 0 || r >= int(db.rows.size())) continue;
        any = true;
        double dy = std::abs(db.rows[size_t(r)].y - ty);
        if (dy >= best) continue;
        const Row& row = db.rows[size_t(r)];
        // the two closest segments with room
        std::array<std::pair<double, int>, 2> cand{{{1e300, -1}, {1e300, -1}}};
        for (int si : row_segs[size_t(r)]) {
          const Seg& s = segs[size_t(si)];
          if (s.region != cell.region) continue;
          if (s.xh - s.xl - s.used < cell.w - 1e-6) continue;
          double dist = tx < s.xl ? s.xl - tx : (tx > s.xh - cell.w ? tx - (s.xh - cell.w) : 0);
          if (dist < cand[0].first) {
            cand[1] = cand[0];
            cand[0] = {dist, si};
          } else if (dist < cand[1].first) {
            cand[1] = {dist, si};
          }
        }
        for (auto& [dist, si] : cand) {
          if (si < 0 || dist + dy >= best) continue;
          double x = trial(segs[size_t(si)], tx, cell.w, row.x0);
          double cost = std::abs(x - tx) + dy;
          if (cost < best) {
            best = cost;
            best_seg = si;
          }
        }
      }
      if (!any) break;
      double dmin = std::abs(db.rows[size_t(std::max(0, r0 - d))].y - ty);
      double dmax = std::abs(db.rows[size_t(std::min(int(db.rows.size()) - 1, r0 + d))].y - ty);
      if (std::min(dmin, dmax) > best && d > 0) break;
    }
    if (best_seg < 0) {
      ++res.failed;
      continue;
    }
    Seg& s = segs[size_t(best_seg)];
    commit(s, c, tx, cell.w, db.rows[size_t(s.row)].x0);
    cell_seg[size_t(c)] = best_seg;
  }

  // final positions from the clusters
  for (Seg& s : segs) {
    const Row& row = db.rows[size_t(s.row)];
    size_t k = 0;
    for (const Cluster& cl : s.cl) {
      double x = cl.x, end = cl.x + cl.w;
      while (k < s.cells.size() && x < end - 1e-6) {
        Cell& c = db.cells[size_t(s.cells[k])];
        c.x = x;
        c.y = row.y;
        c.flip = row.flip;
        x += c.w;
        ++k;
      }
    }
  }
  double sum = 0;
  for (int c : db.movable) {
    if (cell_seg[size_t(c)] < 0) continue;
    double d = std::abs(db.cells[size_t(c)].x - gx[size_t(c)]) + std::abs(db.cells[size_t(c)].y - gy[size_t(c)]);
    sum += d;
    res.max_disp = std::max(res.max_disp, d);
  }
  res.avg_disp = sum / double(std::max<size_t>(1, db.movable.size()));
  res.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  return res;
}

// ------------------------------------------------------------------ checker

std::string check_legal(const Db& db) {
  std::vector<std::vector<int>> row_segs;
  std::vector<Seg> segs = make_segs(db, row_segs);
  char buf[512];
  for (int c : db.movable) {
    const Cell& cell = db.cells[size_t(c)];
    int r = nearest_row(db, cell.y);
    const Row& row = db.rows[size_t(r)];
    if (std::abs(row.y - cell.y) > 1e-6) {
      std::snprintf(buf, sizeof buf, "%s: y %.0f is not on a row", cell.name.c_str(), cell.y);
      return buf;
    }
    if (cell.flip != row.flip) return cell.name + ": orientation differs from its row";
    double k = (cell.x - row.x0) / row.site_w;
    if (std::abs(k - std::round(k)) > 1e-6) return cell.name + ": not on the site grid";
    int seg = -1;
    for (int si : row_segs[size_t(r)])
      if (cell.x >= segs[size_t(si)].xl - 1e-6 && cell.x + cell.w <= segs[size_t(si)].xh + 1e-6) seg = si;
    if (seg < 0) return cell.name + ": outside the row segments (overlaps a fixed object or the row end)";
    if (segs[size_t(seg)].region != cell.region)
      return cell.name + (cell.region < 0 ? ": inside a fence region it does not belong to"
                                          : ": outside its fence region " + db.regions[size_t(cell.region)].name);
    if (!db.pins_clear(c, cell.x, cell.y, cell.flip)) return cell.name + ": a signal pin is under a pin obstruction";
    segs[size_t(seg)].cells.push_back(c);
  }
  for (Seg& s : segs) {
    std::sort(s.cells.begin(), s.cells.end(), [&](int a, int b) { return db.cells[size_t(a)].x < db.cells[size_t(b)].x; });
    for (size_t k = 1; k < s.cells.size(); ++k) {
      const Cell& a = db.cells[size_t(s.cells[k - 1])];
      const Cell& b = db.cells[size_t(s.cells[k])];
      if (a.x + a.w > b.x + 1e-6) return a.name + " overlaps " + b.name;
      double gap = db.edge_gap(s.cells[k - 1], s.cells[k]);
      if (gap > 0 && a.x + a.w + gap > b.x + 1e-6) return a.name + " and " + b.name + ": edge spacing below the rule";
    }
  }
  return "";
}

// ------------------------------------------------------------------ detailed placement

namespace {

struct DpState {
  Db& db;
  std::vector<std::vector<int>> row_segs;
  std::vector<Seg> segs;
  std::vector<int> cell_seg;
  std::vector<int> net_mark;
  int mark = 0;
  std::vector<int> nets_buf;

  explicit DpState(Db& d) : db(d) {
    segs = make_segs(db, row_segs);
    cell_seg.assign(db.cells.size(), -1);
    net_mark.assign(db.nets.size(), 0);
    for (int c : db.movable) {
      const Cell& cell = db.cells[size_t(c)];
      int r = nearest_row(db, cell.y);
      for (int si : row_segs[size_t(r)])
        if (cell.x >= segs[size_t(si)].xl - 1e-6 && cell.x + cell.w <= segs[size_t(si)].xh + 1e-6) {
          segs[size_t(si)].cells.push_back(c);
          cell_seg[size_t(c)] = si;
        }
    }
    for (Seg& s : segs) sort_seg(s);
  }

  void sort_seg(Seg& s) {
    std::sort(s.cells.begin(), s.cells.end(), [&](int a, int b) { return db.cells[size_t(a)].x < db.cells[size_t(b)].x; });
  }

  // Nearest site position to target in the gap [gl, gr) where the cell's pins
  // are clear of pin obstructions.
  bool find_x(int c, const Row& row, double gl, double gr, double target, double& out) const {
    const Cell& cell = db.cells[size_t(c)];
    double lo = gl, hi = gr - cell.w;
    if (hi < lo - 1e-6) return false;
    double x0 = std::max(lo, std::min(hi, snap(target, row.x0, row.site_w)));
    for (int k = 0; k < 2000; ++k) {
      bool inside = false;
      for (int s : {1, -1}) {
        if (k == 0 && s == -1) continue;
        double x = x0 + s * k * row.site_w;
        if (x < lo - 1e-6 || x > hi + 1e-6) continue;
        inside = true;
        if (db.pins_clear(c, x, row.y, row.flip)) {
          out = x;
          return true;
        }
      }
      if (!inside && k > 0) break;
    }
    return false;
  }

  // Re-places a window of cells around cell c in its segment, keeping their
  // order, so that every pin is clear: dynamic programming over the site
  // positions with the displacement from the current positions as the cost.
  // The window grows until a solution exists. Returns false if none does
  // within the whole segment.
  bool repair_window(int c) {
    int si = cell_seg[size_t(c)];
    if (si < 0) return false;
    Seg& s = segs[size_t(si)];
    const Row& row = db.rows[size_t(s.row)];
    const double sw = row.site_w;
    const int n = int(s.cells.size());
    int idx = int(std::find(s.cells.begin(), s.cells.end(), c) - s.cells.begin());
    if (idx >= n) return false;
    // pin obstructions crossing this row, to skip the pin test far from them
    std::vector<std::pair<double, double>> obs;
    for (const Rect& r : db.pin_obs)
      if (r.yh > row.y && r.yl < row.y + row.h) obs.push_back({r.xl, r.xh});
    std::sort(obs.begin(), obs.end());
    auto near_obs = [&](double x0, double x1) {
      auto it = std::lower_bound(obs.begin(), obs.end(), std::make_pair(x1, 1e300));
      while (it != obs.begin()) {
        --it;
        if (it->second > x0) return true;
        if (it->first < x0 - 1e6) break;
      }
      return false;
    };
    const double INF = 1e300;
    // the window may grow to the whole segment unless that is expensive
    // (cells x sites per try: minutes on superblue's long rows); then it
    // stops at 128 cells each side
    const double seg_sites = (s.xh - s.xl) / sw;
    const int kmax = double(n) * seg_sites <= 5e6 ? n : std::min(n, 128);
    for (int k : {4, 8, 16, 32, 64, 128, kmax}) {
      if (k > kmax) continue;
      int lo = std::max(0, idx - k), hi = std::min(n - 1, idx + k);
      double L = lo == 0 ? s.xl : db.cells[size_t(s.cells[size_t(lo - 1)])].x + db.cells[size_t(s.cells[size_t(lo - 1)])].w;
      double R = hi == n - 1 ? s.xh : db.cells[size_t(s.cells[size_t(hi + 1)])].x;
      L = row.x0 + std::ceil((L - row.x0) / sw - 1e-9) * sw;
      int S = int(std::floor((R - L) / sw + 1e-9));
      int m = hi - lo + 1;
      std::vector<int> wsites(static_cast<size_t>(m));
      int total = 0;
      for (int i = 0; i < m; ++i) {
        wsites[size_t(i)] = int(std::lround(db.cells[size_t(s.cells[size_t(lo + i)])].w / sw));
        total += wsites[size_t(i)];
      }
      if (total > S) {
        if (k >= kmax) return false;
        continue;
      }
      // g[t] = min over t' <= t of f_{i-1}(t'); arg[i][t] = the t' for cell i-1
      std::vector<double> f(size_t(S) + 1), g(size_t(S) + 1);
      std::vector<std::vector<int>> arg(size_t(m), std::vector<int>(size_t(S) + 1, -1));
      std::vector<int> garg(size_t(S) + 1);
      for (int i = 0; i < m; ++i) {
        int cid = s.cells[size_t(lo + i)];
        const Cell& ci = db.cells[size_t(cid)];
        for (int t = 0; t <= S; ++t) {
          f[size_t(t)] = INF;
          double x = L + t * sw;
          if (t + wsites[size_t(i)] > S) continue;
          double prev = 0;
          if (i > 0) {
            int tp = t - wsites[size_t(i - 1)];
            if (tp < 0 || g[size_t(tp)] >= INF) continue;
            prev = g[size_t(tp)];
            arg[size_t(i)][size_t(t)] = garg[size_t(tp)];
          }
          if (near_obs(x, x + ci.w) && !db.pins_clear(cid, x, row.y, row.flip)) continue;
          f[size_t(t)] = prev + std::abs(x - ci.x);
        }
        double best = INF;
        int bt = -1;
        for (int t = 0; t <= S; ++t) {
          if (f[size_t(t)] < best) best = f[size_t(t)], bt = t;
          g[size_t(t)] = best;
          garg[size_t(t)] = bt;
        }
      }
      if (g[size_t(S)] >= INF) {
        if (k >= kmax) return false;
        continue;
      }
      int t = garg[size_t(S)];
      for (int i = m - 1; i >= 0; --i) {
        Cell& ci = db.cells[size_t(s.cells[size_t(lo + i)])];
        ci.x = L + t * sw;
        t = arg[size_t(i)][size_t(t)];
      }
      return true;
    }
    return false;
  }

  // Moves every cell with a blocked pin to a position where its pins are
  // clear: to the nearest gap, else by re-placing its neighbors in the row
  // (repair_window). Returns the number of cells repaired;
  // failed counts cells with no spot.
  int repair(int& failed, bool local_first) {
    int moved = 0;
    failed = 0;
    for (int c : db.movable) {
      Cell& cell = db.cells[size_t(c)];
      if (db.pins_clear(c, cell.x, cell.y, cell.flip)) continue;
      if (local_first && repair_window(c)) {
        ++moved;
        continue;
      }
      int r0 = nearest_row(db, cell.y);
      double best = 1e300, bx = 0;
      int bseg = -1;
      for (int d = 0; d < int(db.rows.size()); ++d) {
        if (double(d) * db.row_h > best) break;
        for (int sgn : {1, -1}) {
          if (d == 0 && sgn == -1) continue;
          int r = r0 + sgn * d;
          if (r < 0 || r >= int(db.rows.size())) continue;
          const Row& row = db.rows[size_t(r)];
          for (int si : row_segs[size_t(r)]) {
            const Seg& s = segs[size_t(si)];
            if (s.region != cell.region) continue;
            auto gap = [&](double gl, double gr) {
              double x;
              if (!find_x(c, row, gl, gr, cell.x, x)) return;
              double cost = std::abs(x - cell.x) + std::abs(row.y - cell.y);
              if (cost < best) {
                best = cost;
                bseg = si;
                bx = x;
              }
            };
            double prev = s.xl;
            for (int o : s.cells) {
              if (o == c) continue;
              const Cell& oc = db.cells[size_t(o)];
              gap(prev, oc.x);
              prev = std::max(prev, oc.x + oc.w);
            }
            gap(prev, s.xh);
          }
        }
      }
      if (bseg < 0) {
        if (!local_first && repair_window(c))
          ++moved;
        else
          ++failed;
        continue;
      }
      remove_from(cell_seg[size_t(c)], c);
      const Row& row = db.rows[size_t(segs[size_t(bseg)].row)];
      cell.x = bx;
      cell.y = row.y;
      cell.flip = row.flip;
      insert_into(bseg, c);
      ++moved;
    }
    return moved;
  }

  // unique nets of the given cells
  const std::vector<int>& nets_of(std::initializer_list<int> cells) {
    ++mark;
    nets_buf.clear();
    for (int c : cells) {
      if (c < 0) continue;
      for (int p : db.cell_pins[size_t(c)]) {
        int n = db.pins[size_t(p)].net;
        if (net_mark[size_t(n)] != mark) {
          net_mark[size_t(n)] = mark;
          nets_buf.push_back(n);
        }
      }
    }
    return nets_buf;
  }

  double cost(const std::vector<int>& nets) const {
    double s = 0;
    for (int n : nets) s += db.nets[size_t(n)].weight * db.net_hpwl(n);
    return s;
  }

  // median box of the cell's nets without the cell: center point
  bool optimal_point(int c, double& ox, double& oy) {
    std::vector<double> xs, ys;
    for (int p : db.cell_pins[size_t(c)]) {
      const Net& net = db.nets[size_t(db.pins[size_t(p)].net)];
      if (net.pins.size() > 100) continue;
      double xl = 1e300, xh = -1e300, yl = 1e300, yh = -1e300;
      bool any = false;
      for (int q : net.pins) {
        const Pin& pin = db.pins[size_t(q)];
        if (pin.cell == c) continue;
        double x = db.pin_x(pin), y = db.pin_y(pin);
        xl = std::min(xl, x);
        xh = std::max(xh, x);
        yl = std::min(yl, y);
        yh = std::max(yh, y);
        any = true;
      }
      if (!any) continue;
      xs.push_back(xl);
      xs.push_back(xh);
      ys.push_back(yl);
      ys.push_back(yh);
    }
    if (xs.empty()) return false;
    std::sort(xs.begin(), xs.end());
    std::sort(ys.begin(), ys.end());
    size_t m = xs.size() / 2;
    const Cell& cell = db.cells[size_t(c)];
    ox = 0.5 * (xs[m - 1] + xs[m]) - cell.w / 2;
    oy = 0.5 * (ys[m - 1] + ys[m]) - cell.h / 2;
    return true;
  }

  void remove_from(int si, int c) {
    auto& v = segs[size_t(si)].cells;
    v.erase(std::find(v.begin(), v.end(), c));
  }
  void insert_into(int si, int c) {
    auto& v = segs[size_t(si)].cells;
    auto it = std::lower_bound(v.begin(), v.end(), c,
                               [&](int a, int b) { return db.cells[size_t(a)].x < db.cells[size_t(b)].x; });
    v.insert(it, c);
    cell_seg[size_t(c)] = si;
  }

  // Global move/swap of cell c toward its optimal region. Returns 1 move, 2 swap, 0 none.
  int try_move(int c, int search_rows) {
    double ox = 0, oy = 0;
    if (!optimal_point(c, ox, oy)) return 0;
    Cell& cell = db.cells[size_t(c)];
    if (std::abs(ox - cell.x) < cell.w && std::abs(oy - cell.y) < 0.5 * cell.h) return 0;
    int r0 = nearest_row(db, oy);
    const std::vector<int>& nets = nets_of({c});
    std::vector<int> my_nets = nets;
    double before = cost(my_nets);
    double best_gain = 1e-9;
    int best_kind = 0, best_seg = -1, best_other = -1;
    double best_x = 0;
    const double ocx = cell.x, ocy = cell.y;
    const bool oflip = cell.flip;
    const int oseg = cell_seg[size_t(c)];
    for (int d = -search_rows; d <= search_rows; ++d) {
      int r = r0 + d;
      if (r < 0 || r >= int(db.rows.size())) continue;
      const Row& row = db.rows[size_t(r)];
      for (int si : row_segs[size_t(r)]) {
        const Seg& s = segs[size_t(si)];
        if (s.region != cell.region) continue;
        if (ox + cell.w < s.xl - 4 * cell.w || ox > s.xh + 4 * cell.w) continue;
        // gaps (ignoring c itself)
        double prev = s.xl;
        auto try_gap = [&](double gl, double gr) {
          if (gr - gl < cell.w - 1e-6) return;
          double x;
          if (!find_x(c, row, gl, gr, ox, x)) return;
          cell.x = x;
          cell.y = row.y;
          cell.flip = row.flip;
          double gain = before - cost(my_nets);
          if (gain > best_gain) {
            best_gain = gain;
            best_kind = 1;
            best_seg = si;
            best_x = x;
          }
        };
        int nearest_same = -1;
        double nd = 1e300;
        for (int o : s.cells) {
          if (o == c) continue;
          const Cell& oc = db.cells[size_t(o)];
          if (oc.x + oc.w > ox - 3 * cell.w && oc.x < ox + 4 * cell.w) try_gap(prev, oc.x);
          if (oc.w == cell.w && std::abs(oc.x - ox) < nd) {
            nd = std::abs(oc.x - ox);
            nearest_same = o;
          }
          prev = std::max(prev, oc.x + oc.w);
        }
        try_gap(prev, s.xh);
        cell.x = ocx;
        cell.y = ocy;
        cell.flip = oflip;
        // swap with the nearest same-width cell
        if (nearest_same >= 0 && nd < 2 * cell.w &&
            db.pins_clear(c, db.cells[size_t(nearest_same)].x, db.cells[size_t(nearest_same)].y,
                          db.cells[size_t(nearest_same)].flip) &&
            db.pins_clear(nearest_same, ocx, ocy, oflip)) {
          Cell& oc = db.cells[size_t(nearest_same)];
          const std::vector<int>& both = nets_of({c, nearest_same});
          std::vector<int> bn = both;
          double b0 = cost(bn);
          std::swap(cell.x, oc.x);
          std::swap(cell.y, oc.y);
          std::swap(cell.flip, oc.flip);
          double gain = b0 - cost(bn);
          std::swap(cell.x, oc.x);
          std::swap(cell.y, oc.y);
          std::swap(cell.flip, oc.flip);
          if (gain > best_gain) {
            best_gain = gain;
            best_kind = 2;
            best_seg = si;
            best_other = nearest_same;
          }
        }
      }
    }
    if (best_kind == 1) {
      remove_from(oseg, c);
      const Row& row = db.rows[size_t(segs[size_t(best_seg)].row)];
      cell.x = best_x;
      cell.y = row.y;
      cell.flip = row.flip;
      insert_into(best_seg, c);
      return 1;
    }
    if (best_kind == 2) {
      Cell& oc = db.cells[size_t(best_other)];
      int other_seg = cell_seg[size_t(best_other)];
      remove_from(oseg, c);
      remove_from(other_seg, best_other);
      std::swap(cell.x, oc.x);
      std::swap(cell.y, oc.y);
      std::swap(cell.flip, oc.flip);
      insert_into(other_seg, c);
      insert_into(oseg, best_other);
      return 2;
    }
    return 0;
  }

  // reorder windows of 3 in every segment; returns count of changes
  int reorder_pass() {
    int changed = 0;
    for (Seg& s : segs) {
      for (size_t k = 0; k + 3 <= s.cells.size(); ++k) {
        int a = s.cells[k], b = s.cells[k + 1], c = s.cells[k + 2];
        Cell* cs[3] = {&db.cells[size_t(a)], &db.cells[size_t(b)], &db.cells[size_t(c)]};
        double start = cs[0]->x;
        double ox[3] = {cs[0]->x, cs[1]->x, cs[2]->x};
        const std::vector<int>& nn = nets_of({a, b, c});
        std::vector<int> nets = nn;
        double base = cost(nets), best = base - 1e-9;
        int perm[3] = {0, 1, 2}, bestp[3] = {-1, -1, -1};
        const int ids0[3] = {a, b, c};
        std::sort(perm, perm + 3);
        do {
          double x = start;
          bool clear = true;
          for (int t = 0; t < 3; ++t) {
            cs[perm[t]]->x = x;
            clear = clear && db.pins_clear(ids0[perm[t]], x, cs[perm[t]]->y, cs[perm[t]]->flip);
            x += cs[perm[t]]->w;
          }
          if (!clear) continue;
          double v = cost(nets);
          if (v < best) {
            best = v;
            std::copy(perm, perm + 3, bestp);
          }
        } while (std::next_permutation(perm, perm + 3));
        if (bestp[0] < 0) {
          for (int t = 0; t < 3; ++t) cs[t]->x = ox[t];
          continue;
        }
        double x = start;
        int ids[3] = {a, b, c};
        for (int t = 0; t < 3; ++t) {
          cs[bestp[t]]->x = x;
          x += cs[bestp[t]]->w;
          s.cells[k + size_t(t)] = ids[bestp[t]];
        }
        ++changed;
      }
    }
    return changed;
  }
};

}  // namespace

int repair_pin_access(Db& db, int* failed, bool local_first) {
  int f = 0, moved = 0;
  if (!db.pin_obs.empty()) {
    Padded padded(db);
    DpState st(db);
    moved = st.repair(f, local_first);
  }
  if (failed) *failed = f;
  return moved;
}

DpResult detailed_place(Db& db, const DpOptions& opt) {
  auto t0 = std::chrono::steady_clock::now();
  DpResult res;
  res.hpwl_before = db.hpwl();
  Padded padded(db);
  DpState st(db);
  double prev = db.weighted_hpwl();
  for (int pass = 0; pass < opt.passes; ++pass) {
    int mv = 0, sw = 0;
    for (int c : db.movable) {
      int r = st.try_move(c, opt.search_rows);
      mv += r == 1;
      sw += r == 2;
    }
    int ro = st.reorder_pass();
    res.moves += mv;
    res.swaps += sw;
    res.reorders += ro;
    double now = db.weighted_hpwl();
    if (opt.verbose)
      std::printf("  detailed pass %d: %d moves, %d swaps, %d reorders, hpwl %.5g um\n", pass, mv, sw, ro,
                  db.hpwl() / double(db.dbu));
    if (prev - now < opt.min_gain * prev) break;
    prev = now;
  }
  res.hpwl_after = db.hpwl();
  res.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  return res;
}

}  // namespace pl
