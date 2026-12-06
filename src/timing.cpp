#include "timing.h"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>

#include "util.h"

namespace pl {

namespace {
// Wire capacitance of a net with p pins whose pins span a rectilinear minimum
// spanning tree of length L (um):  C = k * L + a * (p - 1)  [fF]
// a stands for the pin-access stubs. Fitted to Innovus's pre-route extraction
// of two placements of the 4x-scaled ASAP7 AES core (one by Innovus, one by this
// placer); fitted on either and tested on the other it keeps R^2 >= 0.995. An
// HPWL-based fit does not transfer between them (R^2 0.60): many-pin nets with
// clustered sinks route much shorter than their bounding box suggests.
constexpr double kDefaultK = 0.0301, kA = 0.0288;
constexpr int kMstMaxPins = 2000;  // larger nets (clock, reset) use HPWL; they are ideal or false paths

// Wire delay from the driver to a sink ~ kRc * d * C (ps, um, fF): fitted
// (R^2 0.80, 43k connections) to the interconnect delays in Innovus's SDF of
// an Innovus placement of the same design (pre-route extraction), and R^2 0.85
// on this placer's placement, which was not used in the fit. Plain Elmore on
// the extracted RC trees gives a larger k; Innovus's delay calculation
// (effective capacitance) puts less of the RC on the wire.
constexpr double kDefaultRc = 0.0137;
constexpr double kLn9 = 2.1972;
// Wire resistance per um of driver-to-sink distance, from the same extraction
// (total net R = 52 ohm + 15.2 ohm/um * HPWL, R^2 0.978).
constexpr double kDefaultRPerUm = 15.2;
}  // namespace

double TimingModel::wire_cap(int pins, double mst_um) const {
  return cap_per_um_ * mst_um + kA * double(pins - 1);
}

TimingModel::TimingModel(const TimingSetup& s, const Db& db) {
  cap_per_um_ = s.cap_per_um > 0 ? s.cap_per_um : kDefaultK;
  rc_k_ = s.rc_k < 0 ? kDefaultRc : s.rc_k;
  r_per_um_ = s.r_per_um < 0 ? kDefaultRPerUm : s.r_per_um;
  std::string vtext = sta::read_file(s.verilog);
  auto types = sta::cell_types_in_verilog(vtext);
  std::unordered_set<std::string> used(types.begin(), types.end());
  for (const auto& l : s.libs) lib_.read(l, &used);
  nl_ = std::make_unique<sta::Netlist>(sta::read_verilog(vtext, s.top, lib_, s.verilog));
  sdc_ = std::make_unique<sta::Sdc>(sta::read_sdc(sta::read_file(s.sdc), *nl_, s.sdc));
  timer_ = std::make_unique<sta::Timer>(*nl_, *sdc_);

  // Db (cell, pin name) -> Db net, and I/O pin name -> Db net
  std::unordered_map<std::string, int> cell_of;  // unescaped instance name -> Db cell
  for (size_t c = 0; c < db.cells.size(); ++c)
    if (db.cells[c].comp >= 0) cell_of[def_unescape(db.cells[c].name)] = int(c);
  std::unordered_map<std::string, int> port_pin;            // I/O name -> Db pin
  std::map<std::pair<int, std::string>, int> cell_pin;     // (cell, pin name) -> Db pin
  for (size_t i = 0; i < db.pins.size(); ++i) {
    const Pin& p = db.pins[i];
    const Cell& c = db.cells[size_t(p.cell)];
    if (c.comp < 0)
      port_pin[def_unescape(c.name)] = int(i);
    else
      cell_pin[{p.cell, p.name}] = int(i);
  }

  const auto& V = timer_->vertices();
  sta_net_db_.assign(nl_->num_nets(), -1);
  db_net_v_.assign(db.nets.size(), {});
  v_pin_.assign(V.size(), -1);
  size_t matched = 0, missing_inst = 0;
  for (size_t v = 0; v < V.size(); ++v) {
    const sta::Vertex& x = V[v];
    if (x.net < 0) continue;
    int dbp = -1;
    if (x.inst < 0) {
      auto it = port_pin.find(nl_->ports[size_t(x.pin)].name);
      if (it != port_pin.end()) dbp = it->second;
    } else {
      const sta::Instance& inst = nl_->insts[size_t(x.inst)];
      auto it = cell_of.find(inst.name);
      if (it == cell_of.end()) {
        ++missing_inst;
        continue;
      }
      auto jt = cell_pin.find({it->second, inst.cell->pins[size_t(x.pin)].name});
      if (jt != cell_pin.end()) dbp = jt->second;
    }
    if (dbp < 0) continue;
    int dbn = db.pins[size_t(dbp)].net;
    ++matched;
    v_pin_[v] = dbp;
    sta_net_db_[size_t(x.net)] = dbn;
    db_net_v_[size_t(dbn)].push_back(int(v));
  }
  if (missing_inst > 0 || matched == 0)
    throw std::runtime_error("netlist and DEF do not match: " + std::to_string(missing_inst) +
                             " instance pins not found in the DEF");
}

TimingSummary TimingModel::analyze(const Db& db) {
  std::vector<double> cap(nl_->num_nets(), 0.0);
  for (size_t n = 0; n < cap.size(); ++n) {
    int d = sta_net_db_[n];
    if (d < 0) continue;
    int p = int(db.nets[size_t(d)].pins.size());
    double len = p <= kMstMaxPins ? db.net_mst(d) : db.net_hpwl(d);
    cap[n] = wire_cap(p, len / double(db.dbu));
  }
  timer_->set_wire_cap(cap);
  if (rc_k_ > 0) {
    // C of each net = wire + sink pin caps (late, max of rise/fall)
    std::vector<double> ctot = cap;
    const auto& V = timer_->vertices();
    const auto& E = timer_->edges();
    for (const auto& e : E) {
      if (e.arc) continue;
      const sta::Vertex& t = V[size_t(e.to)];
      if (t.inst < 0 || t.net < 0) continue;
      const sta::LibPin& lp = nl_->insts[size_t(t.inst)].cell->pins[size_t(t.pin)];
      ctot[size_t(t.net)] += std::max(lp.rise_cap, lp.fall_cap);
    }
    std::vector<double> d(E.size(), 0.0), sl(E.size(), 0.0);
    std::vector<double> dist_sum(cap.size(), 0.0);
    std::vector<int> dist_n(cap.size(), 0);
    for (size_t i = 0; i < E.size(); ++i) {
      const auto& e = E[i];
      if (e.arc) continue;
      int a = v_pin_[size_t(e.from)], b = v_pin_[size_t(e.to)];
      int n = V[size_t(e.from)].net;
      if (a < 0 || b < 0 || n < 0) continue;
      double dist = (std::abs(db.pin_x(db.pins[size_t(a)]) - db.pin_x(db.pins[size_t(b)])) + std::abs(db.pin_y(db.pins[size_t(a)]) - db.pin_y(db.pins[size_t(b)]))) / double(db.dbu);
      d[i] = rc_k_ * dist * ctot[size_t(n)];
      dist_sum[size_t(n)] += dist;
      ++dist_n[size_t(n)];
      sl[i] = kLn9 * d[i];
    }
    if (const char* f = std::getenv("PL_DUMP_WIRE")) {  // debug: per-connection model inputs
      if (FILE* o = std::fopen(f, "w")) {
        std::fprintf(o, "from\tto\tdist_um\tc_total_ff\tpins\tdelay_ps\n");
        for (size_t i = 0; i < E.size(); ++i) {
          if (E[i].arc || d[i] == 0) continue;
          int n = V[size_t(E[i].from)].net;
          std::fprintf(o, "%s\t%s\t%.3f\t%.4f\t%zu\t%.3f\n", timer_->vertex_name(E[i].from).c_str(),
                       timer_->vertex_name(E[i].to).c_str(), d[i] / (rc_k_ * ctot[size_t(n)]), ctot[size_t(n)],
                       db.nets[size_t(sta_net_db_[size_t(n)])].pins.size(), d[i]);
        }
        std::fclose(o);
      }
    }
    timer_->set_wire_delay(std::move(d), std::move(sl));
    // Effective capacitance: half the wire cap at the driver, the rest behind
    // the resistance of the mean driver-to-sink path.
    if (r_per_um_ > 0) {
      std::vector<sta::Timer::PiLoad> pi(cap.size());
      for (size_t n = 0; n < cap.size(); ++n)
        if (dist_n[n] > 0) pi[n] = {0.5 * cap[n], r_per_um_ * dist_sum[n] / dist_n[n]};
      timer_->set_net_pi(std::move(pi));
    } else {
      timer_->set_net_pi({});
    }
  }
  timer_->run();

  TimingSummary s;
  std::unordered_map<int, double> worst;  // endpoint vertex -> worst setup slack
  for (const auto& ep : timer_->endpoints()) {
    if (!sta::is_late(ep.kind)) continue;
    auto it = worst.find(ep.vertex);
    if (it == worst.end() || ep.slack < it->second) worst[ep.vertex] = ep.slack;
  }
  if (const char* f = std::getenv("PL_DUMP_ENDS")) {  // debug: worst setup slack per endpoint
    if (FILE* o = std::fopen(f, "w")) {
      std::fprintf(o, "endpoint\tslack_ps\n");
      for (auto& [v, sl] : worst) std::fprintf(o, "%s\t%.3f\n", timer_->vertex_name(v).c_str(), sl);
      std::fclose(o);
    }
  }
  bool first = true;
  for (auto& [v, sl] : worst) {
    if (first || sl < s.wns) s.wns = sl;
    first = false;
    if (sl < 0) {
      s.tns += sl;
      ++s.violating;
    }
  }
  net_slack_.assign(db.nets.size(), std::numeric_limits<double>::quiet_NaN());
  for (size_t n = 0; n < db.nets.size(); ++n)
    for (int v : db_net_v_[n]) {
      if (timer_->is_clock_pin(v)) continue;
      double sl = timer_->slack(v, sta::kLate);
      if (std::isnan(sl)) continue;
      if (std::isnan(net_slack_[n]) || sl < net_slack_[n]) net_slack_[n] = sl;
    }
  return s;
}

std::string TimingModel::worst_path() const {
  const sta::Endpoint* w = nullptr;
  const char* to = std::getenv("PL_PATH_TO");  // debug: worst path to this pin instead
  for (const auto& ep : timer_->endpoints()) {
    if (!sta::is_late(ep.kind)) continue;
    if (to && timer_->vertex_name(ep.vertex) != to) continue;
    if (!w || ep.slack < w->slack) w = &ep;
  }
  if (!w) return "";
  std::string out;
  char buf[512];
  std::snprintf(buf, sizeof buf, "worst setup path: slack %.1f ps at %s\n", w->slack,
                timer_->vertex_name(w->vertex).c_str());
  out += buf;
  for (const sta::PathPoint& p : timer_->trace(*w)) {
    const sta::Vertex& v = timer_->vertices()[size_t(p.vertex)];
    const char* cell = v.inst >= 0 ? nl_->insts[size_t(v.inst)].cell->name.c_str() : "port";
    std::snprintf(buf, sizeof buf, "  %-44s %-26s %s delay %7.1f arrival %7.1f slew %6.1f load %6.2f\n",
                  timer_->vertex_name(p.vertex).c_str(), cell, p.edge == sta::kRise ? "R" : "F", p.delay, p.arrival,
                  p.slew, p.load);
    out += buf;
  }
  return out;
}

TimingSummary TimingModel::update_net_weights(Db& db, double worst_fraction, double max_weight) {
  TimingSummary s = analyze(db);
  std::vector<double> sl;
  for (double x : net_slack_)
    if (!std::isnan(x)) sl.push_back(x);
  if (sl.empty()) return s;
  std::sort(sl.begin(), sl.end());
  size_t k = std::min(sl.size() - 1, size_t(double(sl.size()) * worst_fraction));
  double cut = sl[k], wns = sl[0];
  if (cut <= wns) return s;
  for (size_t n = 0; n < db.nets.size(); ++n) {
    double x = net_slack_[n];
    if (std::isnan(x) || x >= cut) continue;
    double c = (cut - x) / (cut - wns);
    db.nets[n].weight *= 1.0 + (max_weight - 1.0) * c;
    ++s.reweighted;
  }
  return s;
}

}  // namespace pl
