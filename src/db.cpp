#include "db.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <stdexcept>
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

// Metal number of a layer name ("M2" -> 2), 0 if it is not a metal layer.
int metal(const std::string& layer) {
  if (layer.size() < 2 || (layer[0] != 'M' && layer[0] != 'm')) return 0;
  for (size_t i = 1; i < layer.size(); ++i)
    if (!std::isdigit(static_cast<unsigned char>(layer[i]))) return 0;
  return std::stoi(layer.substr(1));
}

bool Db::pins_clear(int c, double x, double y, bool flip) const {
  if (pin_obs.empty()) return true;
  const Cell& cell = cells[size_t(c)];
  std::vector<const Pin*> all;
  for (int p : cell_pins[size_t(c)]) all.push_back(&pins[size_t(p)]);
  if (size_t(c) < cell_unrouted.size())
    for (int p : cell_unrouted[size_t(c)]) all.push_back(&unrouted_pins[size_t(p)]);
  for (const Pin* pp : all) {
    const Pin& pin = *pp;
    double py = y + (flip ? cell.h - pin.dy : pin.dy);
    for (const Rect& r : pin_obs) {
      if (py <= r.yl || py >= r.yh) continue;
      for (auto& [a, b] : pin.xspans)
        if (x + a <= r.xl && x + b >= r.xh) return false;
    }
    for (const Pin::Shape& s : pin.shapes) {  // via room on the layer below
      double covered = 0;
      bool below = false;
      for (size_t k = 0; k < pin_obs.size(); ++k) {
        const Rect& r = pin_obs[k];
        if (pin_obs_layer[k] != s.layer + 1 || s.layer == 0 || py <= r.yl || py >= r.yh) continue;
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

  for (const SpecialWire& w : def.special_wires)
    if (std::find(opt.pin_obs_layers.begin(), opt.pin_obs_layers.end(), w.layer) != opt.pin_obs_layers.end())
      db.pin_obs.push_back(w.r), db.pin_obs_layer.push_back(metal(w.layer));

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

  // row segments: subtract fixed objects with area
  for (Row& r : db.rows) {
    std::vector<std::pair<double, double>> cuts;
    for (const Cell& c : db.cells) {
      if (!c.fixed || c.w <= 0 || c.h <= 0) continue;
      if (c.y >= r.y + r.h || c.y + c.h <= r.y) continue;
      cuts.push_back({c.x, c.x + c.w});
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
