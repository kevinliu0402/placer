#include "db.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <stdexcept>
#include <tuple>
#include <unordered_map>
#include <unordered_set>

namespace pl {

double Db::net_mst(int n) const {
  const Net& net = nets[size_t(n)];
  size_t k = net.pins.size();
  if (k < 2) return 0;
  std::vector<double> x(k), y(k), best(k, 1e300);
  std::vector<char> in(k, 0);
  for (size_t i = 0; i < k; ++i) {
    x[i] = pin_x(pins[size_t(net.pins[i])]);
    y[i] = pin_y(pins[size_t(net.pins[i])]);
  }
  double total = 0;
  size_t cur = 0;
  in[0] = 1;
  for (size_t step = 1; step < k; ++step) {
    size_t nxt = k;
    for (size_t j = 0; j < k; ++j) {
      if (in[j]) continue;
      double d = std::abs(x[j] - x[cur]) + std::abs(y[j] - y[cur]);
      if (d < best[j]) best[j] = d;
      if (nxt == k || best[j] < best[nxt]) nxt = j;
    }
    in[nxt] = 1;
    total += best[nxt];
    cur = nxt;
  }
  return total;
}

double Db::net_hpwl(int n) const {
  const Net& net = nets[size_t(n)];
  if (net.pins.size() < 2) return 0;
  double xl = 1e300, xh = -1e300, yl = 1e300, yh = -1e300;
  for (int p : net.pins) {
    const Pin& pin = pins[size_t(p)];
    double x = pin_x(pin), y = pin_y(pin);
    xl = std::min(xl, x);
    xh = std::max(xh, x);
    yl = std::min(yl, y);
    yh = std::max(yh, y);
  }
  return (xh - xl) + (yh - yl);
}

int metal(const std::string& layer) {
  std::string l;
  for (char ch : layer) l += char(std::tolower(static_cast<unsigned char>(ch)));
  size_t k = l.rfind("metal", 0) == 0 ? 5 : (l.size() >= 2 && l[0] == 'm' ? 1 : std::string::npos);
  if (k == std::string::npos || k >= l.size()) return 0;
  for (size_t i = k; i < l.size(); ++i)
    if (!std::isdigit(static_cast<unsigned char>(l[i]))) return 0;
  return std::stoi(l.substr(k));
}

bool Region::contains(double x0, double y0, double x1, double y1) const {
  for (const Rect& r : rects)
    if (x0 >= r.xl - 1e-6 && x1 <= r.xh + 1e-6 && y0 >= r.yl - 1e-6 && y1 <= r.yh + 1e-6) return true;
  return false;
}

double Db::edge_space(int a, int b) const {
  if (a == 0 || b == 0) return 0;
  for (const EdgeSpacing& e : edge_spacing)
    if ((e.a == a && e.b == b) || (e.a == b && e.b == a)) return e.spacing;
  return 0;
}

void edge_pads(const Db& db, std::vector<double>& pad_l, std::vector<double>& pad_r) {
  pad_l.assign(db.cells.size(), 0);
  pad_r.assign(db.cells.size(), 0);
  if (db.edge_spacing.empty()) return;
  int tmax = 0;
  for (const EdgeSpacing& e : db.edge_spacing) tmax = std::max({tmax, e.a, e.b});
  // pad per type: half the self spacing first, then raise until every pair is met
  std::vector<double> pad(size_t(tmax) + 1, 0);
  for (int t = 1; t <= tmax; ++t) pad[size_t(t)] = db.edge_space(t, t) > 0 ? db.edge_space(t, t) : 0;
  for (int a = 1; a <= tmax; ++a)
    for (int b = 1; b <= tmax; ++b) {
      double need = db.edge_space(a, b) - pad[size_t(a)] - pad[size_t(b)];
      if (need > 0) pad[size_t(pad[size_t(a)] >= pad[size_t(b)] ? a : b)] += need;
    }
  for (double& p : pad) p = std::ceil(p / db.site_w - 1e-9) * db.site_w;
  for (size_t k = 0; k < db.cells.size(); ++k) {
    const Cell& c = db.cells[k];
    if (c.fixed) continue;
    if (c.edge_l > 0 && c.edge_l <= tmax) pad_l[k] = pad[size_t(c.edge_l)];
    if (c.edge_r > 0 && c.edge_r <= tmax) pad_r[k] = pad[size_t(c.edge_r)];
  }
}

bool Db::pins_clear(int c, double x, double y, bool flip) const {
  if (pin_obs.empty()) return true;
  const Cell& cell = cells[size_t(c)];
  std::vector<const Pin*> all;
  for (int p : cell_pins[size_t(c)]) all.push_back(&pins[size_t(p)]);
  if (size_t(c) < cell_unrouted.size())
    for (int p : cell_unrouted[size_t(c)]) all.push_back(&unrouted_pins[size_t(p)]);
  if (obs_band_n != pin_obs.size()) {  // index the obstructions by y band
    obs_band_n = pin_obs.size();
    obs_band_h = row_h > 0 ? row_h : 1;
    obs_band_y0 = die.yl;
    int nb = std::max(1, int(std::ceil((die.yh - die.yl) / obs_band_h)) + 1);
    obs_band.assign(size_t(nb), {});
    for (size_t k = 0; k < pin_obs.size(); ++k) {
      int b0 = std::clamp(int(std::floor((pin_obs[k].yl - obs_band_y0) / obs_band_h)), 0, nb - 1);
      int b1 = std::clamp(int(std::floor((pin_obs[k].yh - obs_band_y0) / obs_band_h)), 0, nb - 1);
      for (int b = b0; b <= b1; ++b) obs_band[size_t(b)].push_back(int(k));
    }
  }
  for (const Pin* pp : all) {
    const Pin& pin = *pp;
    double py = y + (flip ? cell.h - pin.dy : pin.dy);
    int band = std::clamp(int(std::floor((py - obs_band_y0) / obs_band_h)), 0, int(obs_band.size()) - 1);
    const std::vector<int>& near = obs_band[size_t(band)];
    for (int k : near) {
      const Rect& r = pin_obs[size_t(k)];
      if (py <= r.yl || py >= r.yh) continue;
      for (auto& [a, b] : pin.xspans)
        if (x + a <= r.xl && x + b >= r.xh) return false;
    }
    for (const Pin::Shape& s : pin.shapes) {  // via room on the layer below
      double covered = 0;
      bool below = false;
      for (int kk : near) {
        const size_t k = size_t(kk);
        const Rect& r = pin_obs[k];
        if (s.layer == 0 || py <= r.yl || py >= r.yh) continue;
        // a pin shape on the obstruction's own layer may not touch it (short)
        if (pin_obs_layer[k] == s.layer && x + s.xh > r.xl && x + s.xl < r.xh) return false;
        if (pin_obs_layer[k] != s.layer + 1) continue;
        double ov = std::min(x + s.xh, r.xh) - std::max(x + s.xl, r.xl);
        if (ov > 0) covered += ov, below = true;
      }
      if (below && (s.xh - s.xl) - covered < 2 * s.h) return false;
    }
  }
  return true;
}

double Db::hpwl() const {
  double s = 0;
  for (size_t n = 0; n < nets.size(); ++n) s += net_hpwl(int(n));
  return s;
}

double Db::weighted_hpwl() const {
  double s = 0;
  for (size_t n = 0; n < nets.size(); ++n) s += nets[n].weight * net_hpwl(int(n));
  return s;
}

namespace {

bool flipped(const std::string& orient) { return orient == "FS" || orient == "S"; }

}  // namespace

Db build_db(const Lef& lef, const Def& def, BuildOptions opt) {
  Db db;
  db.dbu = def.dbu;
  db.die = def.die;
  const double u = double(def.dbu);
  if (def.rows.empty()) throw std::runtime_error("DEF has no rows");

  // rows
  std::vector<double> ys;
  for (const DefRow& r : def.rows) ys.push_back(double(r.y));
  std::sort(ys.begin(), ys.end());
  double pitch = 0;
  for (size_t k = 1; k < ys.size(); ++k)
    if (ys[k] > ys[k - 1] && (pitch == 0 || ys[k] - ys[k - 1] < pitch)) pitch = ys[k] - ys[k - 1];
  bool first = true;
  for (const DefRow& r : def.rows) {
    if (r.ny != 1) throw std::runtime_error("ROW " + r.name + ": only horizontal rows (BY 1) are supported");
    Row row;
    row.y = double(r.y);
    row.x0 = double(r.x);
    row.site_w = double(r.sx > 0 ? r.sx : 1);
    row.flip = flipped(r.orient);
    row.segs.push_back({row.x0, row.x0 + double(r.nx) * row.site_w});
    db.rows.push_back(row);
    Rect b{row.segs[0].xl, row.y, row.segs[0].xh, row.y};
    if (first) {
      db.core = b;
      first = false;
    } else {
      db.core = {std::min(db.core.xl, b.xl), std::min(db.core.yl, b.yl), std::max(db.core.xh, b.xh),
                 std::max(db.core.yh, b.yh)};
    }
  }
  std::sort(db.rows.begin(), db.rows.end(), [](const Row& a, const Row& b) { return a.y < b.y; });
  db.site_w = db.rows[0].site_w;

  // components
  std::unordered_map<std::string, int> comp_cell;
  std::vector<const Macro*> cell_macro;
  for (size_t k = 0; k < def.comps.size(); ++k) {
    const DefComp& m = def.comps[k];
    auto it = lef.macros.find(m.macro);
    if (it == lef.macros.end()) throw std::runtime_error("component " + m.name + ": macro " + m.macro + " not in LEF");
    Cell c;
    c.name = m.name;
    c.comp = int(k);
    c.w = std::round(it->second.w * u);
    c.h = std::round(it->second.h * u);
    c.fixed = m.status == "FIXED" || m.status == "COVER";
    c.edge_l = it->second.edge_left;
    c.edge_r = it->second.edge_right;
    if (!m.status.empty()) {
      c.x = double(m.x);
      c.y = double(m.y);
      c.flip = flipped(m.orient);
    } else {
      c.x = (db.core.xl + db.core.xh) / 2 - c.w / 2;
      c.y = (db.core.yl + db.core.yh) / 2 - c.h / 2;
    }
    comp_cell[m.name] = int(db.cells.size());
    db.cells.push_back(c);
    cell_macro.push_back(&it->second);
  }
  if (pitch == 0) {
    for (const Cell& c : db.cells)
      if (!c.fixed) {
        pitch = c.h;
        break;
      }
  }
  db.row_h = pitch;
  for (Row& r : db.rows) r.h = pitch;
  db.core.yh += pitch;

  // fence regions and their cells
  std::unordered_map<std::string, int> region_of;
  for (const DefRegion& r : def.regions) {
    if (!r.type.empty() && r.type != "FENCE") continue;  // guides are not enforced
    region_of[r.name] = int(db.regions.size());
    db.regions.push_back({r.name, r.rects});
  }
  if (!db.regions.empty()) {
    std::vector<std::pair<std::string, int>> pats;  // pattern -> region
    for (const DefGroup& g : def.groups) {
      auto it = region_of.find(g.region);
      if (it == region_of.end()) continue;
      for (const std::string& p : g.patterns) pats.push_back({p, it->second});
    }
    for (size_t k = 0; k < def.comps.size(); ++k) {
      Cell& c = db.cells[k];
      if (c.fixed) continue;
      const DefComp& m = def.comps[k];
      if (!m.region.empty()) {
        auto it = region_of.find(m.region);
        if (it != region_of.end()) c.region = it->second;
        continue;
      }
      for (const auto& [p, r] : pats)
        if (glob_match(p, m.name)) {
          c.region = r;
          break;
        }
    }
  }
  for (const EdgeSpacing& e : lef.edge_spacing) db.edge_spacing.push_back({e.a, e.b, std::round(e.spacing * u)});

  // I/O pins: zero-size fixed cells
  std::unordered_map<std::string, int> port_cell;
  for (const DefPin& p : def.pins) {
    Cell c;
    c.name = p.name;
    c.fixed = true;
    c.x = double(p.x);
    c.y = double(p.y);
    if (!p.placed) {  // unplaced I/O: center of the die
      c.x = (db.die.xl + db.die.xh) / 2;
      c.y = (db.die.yl + db.die.yh) / 2;
    }
    port_cell[p.name] = int(db.cells.size());
    db.cells.push_back(c);
    cell_macro.push_back(nullptr);
  }

  // placement blockages: fixed cells without pins
  for (const Rect& b : def.place_blockages) {
    Cell c;
    c.name = "<blockage>";
    c.fixed = true;
    c.x = b.xl;
    c.y = b.yl;
    c.w = b.w();
    c.h = b.h();
    db.cells.push_back(c);
    cell_macro.push_back(nullptr);
  }

  // pre-routes as obstructions (only where they cross the rows)
  for (const SpecialWire& w : def.special_wires) {
    if (std::find(opt.preroute_obs_layers.begin(), opt.preroute_obs_layers.end(), w.layer) ==
        opt.preroute_obs_layers.end())
      continue;
    Rect r{std::max(w.r.xl, db.core.xl), std::max(w.r.yl, db.core.yl), std::min(w.r.xh, db.core.xh),
           std::min(w.r.yh, db.core.yh)};
    if (r.w() <= 0 || r.h() <= 0) continue;
    Cell c;
    c.name = "<preroute " + w.layer + ">";
    c.fixed = true;
    c.x = r.xl;
    c.y = r.yl;
    c.w = r.w();
    c.h = r.h();
    db.cells.push_back(c);
    cell_macro.push_back(nullptr);
  }

  // routing layers and obstructions
  for (const LefLayer& l : lef.layers)
    if (l.routing && l.pitch > 0 && metal(l.name) > 0)
      db.route_layers.push_back({metal(l.name), l.horizontal, std::round(l.pitch * u)});
  for (const SpecialWire& w : def.special_wires)
    if (metal(w.layer) > 0) db.route_obs.push_back({metal(w.layer), w.r});
  for (const LayerRect& b : def.route_blockages)
    if (metal(b.layer) > 0) db.route_obs.push_back({metal(b.layer), b.r});
  for (size_t k = 0; k < def.comps.size(); ++k) {
    const Cell& c = db.cells[k];
    const Macro* m = cell_macro[k];
    if (!c.fixed || !m) continue;
    for (const MacroPin::Shape& o : m->obs) {
      int mt = metal(o.layer);
      if (mt <= 0) continue;
      double yl = c.flip ? m->h - o.r.yh : o.r.yl, yh = c.flip ? m->h - o.r.yl : o.r.yh;
      db.route_obs.push_back({mt, {c.x + o.r.xl * u, c.y + yl * u, c.x + o.r.xh * u, c.y + yh * u}});
    }
  }
  // OBS of fixed macros on the pin-obstruction layers: a cell pin on that
  // layer abutting the macro would touch it (Innovus check_place reports the
  // cell as overlapping the macro)
  for (size_t k = 0; k < def.comps.size(); ++k) {
    const Cell& c = db.cells[k];
    const Macro* m = cell_macro[k];
    if (!c.fixed || !m) continue;
    for (const MacroPin::Shape& o : m->obs) {
      if (std::find(opt.pin_obs_layers.begin(), opt.pin_obs_layers.end(), o.layer) == opt.pin_obs_layers.end()) continue;
      const double mg = opt.pin_obs_margin * db.dbu;
      double yl = c.flip ? m->h - o.r.yh : o.r.yl, yh = c.flip ? m->h - o.r.yl : o.r.yh;
      db.pin_obs.push_back({c.x + o.r.xl * u - mg, c.y + yl * u - mg, c.x + o.r.xh * u + mg, c.y + yh * u + mg});
      db.pin_obs_layer.push_back(metal(o.layer));
    }
  }
  for (const SpecialWire& w : def.special_wires)
    if (std::find(opt.pin_obs_layers.begin(), opt.pin_obs_layers.end(), w.layer) != opt.pin_obs_layers.end())
    {
      const double m = opt.pin_obs_margin * db.dbu;
      db.pin_obs.push_back({w.r.xl - m, w.r.yl - m, w.r.xh + m, w.r.yh + m});
      db.pin_obs_layer.push_back(metal(w.layer));
    }

  // nets
  std::unordered_set<std::string> ignore_pin, ignore_net(opt.ignore_nets.begin(), opt.ignore_nets.end());
  std::vector<Pin> unrouted;
  for (const auto& [c, p] : opt.ignore_pins) ignore_pin.insert(c + "/" + p);
  for (const DefNet& dn : def.nets) {
    if (dn.use == "POWER" || dn.use == "GROUND") continue;
    if (ignore_net.count(dn.name)) continue;
    Net net;
    net.name = dn.name;
    std::vector<Pin> pins;
    for (const DefConn& k : dn.conns) {
      Pin p;
      if (k.comp == "PIN") {
        auto it = port_cell.find(k.pin);
        if (it == port_cell.end()) continue;
        p.cell = it->second;
      } else {
        auto it = comp_cell.find(k.comp);
        if (it == comp_cell.end()) throw std::runtime_error("net " + dn.name + ": unknown component " + k.comp);
        p.cell = it->second;
        bool ignored = !ignore_pin.empty() && ignore_pin.count(k.comp + "/" + k.pin);
        const Macro* m = cell_macro[size_t(p.cell)];
        int pi = m->pin_index(k.pin);
        if (pi < 0) continue;  // power pin
        p.name = k.pin;
        p.dx = std::round(m->pins[size_t(pi)].x * u);
        for (auto& [a, b] : m->pins[size_t(pi)].xspans) p.xspans.push_back({std::round(a * u), std::round(b * u)});
        for (const auto& s : m->pins[size_t(pi)].shapes)
          p.shapes.push_back({metal(s.layer), std::round(s.r.xl * u), std::round(s.r.xh * u), std::round(s.r.h() * u)});
        p.dy = std::round(m->pins[size_t(pi)].y * u);
        if (ignored) {
          p.name = k.pin;
          unrouted.push_back(p);
          continue;
        }
      }
      pins.push_back(p);
    }
    if (pins.size() < 2) continue;
    if (opt.skip_net_degree > 0 && int(pins.size()) > opt.skip_net_degree) continue;
    int nid = int(db.nets.size());
    for (Pin& p : pins) {
      p.net = nid;
      net.pins.push_back(int(db.pins.size()));
      db.pins.push_back(p);
    }
    db.nets.push_back(std::move(net));
  }
  db.cell_pins.assign(db.cells.size(), {});
  for (size_t p = 0; p < db.pins.size(); ++p) db.cell_pins[size_t(db.pins[p].cell)].push_back(int(p));
  db.unrouted_pins = std::move(unrouted);
  db.cell_unrouted.assign(db.cells.size(), {});
  for (size_t p = 0; p < db.unrouted_pins.size(); ++p)
    db.cell_unrouted[size_t(db.unrouted_pins[p].cell)].push_back(int(p));

  // row segments: subtract fixed objects with area, then split at fence regions
  std::vector<const Cell*> fixed_cells;
  for (const Cell& c : db.cells)
    if (c.fixed && c.w > 0 && c.h > 0) fixed_cells.push_back(&c);
  for (Row& r : db.rows) {
    std::vector<std::pair<double, double>> cuts;
    for (const Cell* c : fixed_cells) {
      if (c->y >= r.y + r.h || c->y + c->h <= r.y) continue;
      cuts.push_back({c->x, c->x + c->w});
    }
    // fence rectangles: (xl, xh, region); one covering the row only partly
    // in y is cut out of the row for everyone
    std::vector<std::tuple<double, double, int>> fence;
    for (size_t g = 0; g < db.regions.size(); ++g)
      for (const Rect& f : db.regions[g].rects) {
        if (f.yl >= r.y + r.h - 1e-6 || f.yh <= r.y + 1e-6) continue;
        if (f.yl <= r.y + 1e-6 && f.yh >= r.y + r.h - 1e-6)
          fence.push_back({f.xl, f.xh, int(g)});
        else
          cuts.push_back({f.xl, f.xh});
      }
    std::sort(cuts.begin(), cuts.end());
    std::vector<Segment> segs;
    double x = r.segs[0].xl, end = r.segs[0].xh;
    for (auto& [a, b] : cuts) {
      if (b <= x) continue;
      if (a > x) segs.push_back({x, std::min(a, end)});
      x = std::max(x, b);
      if (x >= end) break;
    }
    if (x < end) segs.push_back({x, end});
    if (!fence.empty()) {
      // merge the fence intervals of each region, then cut every segment at them
      std::sort(fence.begin(), fence.end(), [](const auto& a, const auto& b) {
        return std::get<2>(a) != std::get<2>(b) ? std::get<2>(a) < std::get<2>(b) : std::get<0>(a) < std::get<0>(b);
      });
      std::vector<std::tuple<double, double, int>> merged;
      for (const auto& f : fence) {
        if (!merged.empty() && std::get<2>(merged.back()) == std::get<2>(f) &&
            std::get<0>(f) <= std::get<1>(merged.back()) + 1e-6)
          std::get<1>(merged.back()) = std::max(std::get<1>(merged.back()), std::get<1>(f));
        else
          merged.push_back(f);
      }
      std::sort(merged.begin(), merged.end());
      std::vector<Segment> split;
      for (const Segment& s : segs) {
        double cur = s.xl;
        for (const auto& [fa, fb, g] : merged) {
          double a = std::max(fa, s.xl), b = std::min(fb, s.xh);
          if (b <= a) continue;
          if (a > cur) split.push_back({cur, a, -1});
          split.push_back({std::max(a, cur), b, g});
          cur = std::max(cur, b);
        }
        if (cur < s.xh) split.push_back({cur, s.xh, -1});
      }
      segs = split;
    }
    r.segs.clear();
    for (Segment s : segs) {  // snap inward to the site grid
      s.xl = r.x0 + std::ceil((s.xl - r.x0) / r.site_w - 1e-9) * r.site_w;
      s.xh = r.x0 + std::floor((s.xh - r.x0) / r.site_w + 1e-9) * r.site_w;
      if (s.xh > s.xl) r.segs.push_back(s);
    }
  }

  for (size_t k = 0; k < db.cells.size(); ++k)
    if (!db.cells[k].fixed) db.movable.push_back(int(k));
  return db;
}

std::vector<DefComp> placed_comps(const Db& db, const Def& def) {
  std::vector<DefComp> out = def.comps;
  for (const Cell& c : db.cells) {
    if (c.comp < 0 || c.fixed) continue;
    DefComp& m = out[size_t(c.comp)];
    m.status = "PLACED";
    m.x = std::lround(c.x);
    m.y = std::lround(c.y);
    m.orient = c.flip ? "FS" : "N";
  }
  return out;
}

}  // namespace pl
