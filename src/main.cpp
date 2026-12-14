// placer: command-line driver.
//
//   placer -lef cells.lef [-lef ...] -def floorplan.def -out placed.def
//          [-density 1.0] [-bins N] [-overflow 0.1] [-no_detail] [-seed N] [-quiet]
//          [-gpu | -gpu_fp64] [-profile]  Nesterov loop on the GPU (make GPU=1); phase timers
//          [-preroute_obs LAYER]...   power wires on LAYER are placement obstructions
//          [-pin_obs LAYER]...        power wires on LAYER must not cover a signal pin
//          [-pin_obs_margin UM]       keep pins this far from those wires (spacing + half a via pad)
//          [-pin_repair_local]        fix blocked pins by re-placing row neighbors first
//          [-route_layers LO HI]      report routing demand vs supply on metal LO..HI
//          [-route_derate F]          share of routing tracks counted as supply (default 1)
//          [-inflate]                 routability: inflate cells in congested bins during global placement
//          [-fof]                     report the ISPD 2015 density penalty f_of (limit = -density)
//          power-driven: [-saif act.saif [-saif_scope tb/dut]] reports the switched wirelength
//          (sum of toggle rate x HPWL); -power also weights each net by its toggle rate
//          [-power_beta B (0..1, default 0.5)] [-power_wmax W (default 4)]
//          timing-driven (uses sta-engine):
//          [-lib a.lib ...] [-verilog net.v -top top -sdc c.sdc] [-td] [-cap_per_um fF] [-rc_k K]
//   placer -lef ... -def floorplan.def -eval placed.def [timing options]
//          scores another tool's placement (cell positions from placed.def,
//          nets from floorplan.def): HPWL, legality, timing. -dump_nets f.tsv
//          writes each net's pin count and HPWL.
#include <algorithm>
#include <cmath>
#include <chrono>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>
#include <unordered_map>
#include <vector>

#include "db.h"
#include "congestion.h"
#include "gp.h"
#include "scan.h"
#include "legal.h"
#include "lefdef.h"
#include "power.h"
#include "timing.h"
#include "util.h"  // sta-engine: read_file (.gz aware)

using namespace pl;

namespace {

void usage() {
  std::cerr << "usage: placer -lef <cells.lef>... -def <floorplan.def> -out <placed.def>\n"
               "              [-density D] [-bins N] [-overflow T] [-no_detail] [-seed N] [-quiet] [-gpu|-gpu_fp64] [-profile]\n"
               "              [-scandef chains.scandef [-scan_enable scan_en] [-scan_keep]\n"
               "               [-scan_reorder|-scan_within] [-scandef_out F] [-scan_eco F.tcl]]\n"
               "              [-preroute_obs LAYER]... [-pin_obs LAYER]... [-pin_obs_margin UM] [-route_supply S]\n"
               "              [-pin_repair_local] [-route_layers LO HI] [-route_derate F] [-inflate] [-fof]\n"
               "              [-saif act.saif [-saif_scope tb/dut] [-power [-power_beta B] [-power_wmax W]]]\n"
               "              [-lib <lib>... -verilog <net.v> -top <module> -sdc <file.sdc>] [-td] [-cap_per_um C] [-rc_k K (0 = no wire RC)] [-r_per_um R (0 = lumped load)]\n"
               "       placer -lef <cells.lef>... -def <floorplan.def> -eval <placed.def> [-dump_nets nets.tsv] [-path] [timing options]\n";
}

double since(std::chrono::steady_clock::time_point t) {
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count();
}

}  // namespace

int main(int argc, char** argv) {
  std::vector<std::string> lefs, libs;
  std::string def_in, def_out, verilog, top, sdc, eval, dump_nets;
  GpOptions gp;
  BuildOptions bopt;
  bool detail = true, td = false, paths = false;
  double cap_per_um = 0, rc_k = -1, route_supply = 0, r_per_um = -1;
  int route_lo = 0, route_hi = 0;
  double route_derate = 1.0;
  bool inflate = false, fof = false, pin_local = false;
  std::string scandef_in, scandef_out, scan_eco, scan_enable = "scan_en";
  bool scan_reorder = false, scan_within = false, scan_keep = false;
  std::string saif, saif_scope;
  bool power = false;
  double power_beta = 0.5, power_wmax = 4.0;
  for (int i = 1; i < argc; ++i) {
    std::string a = argv[i];
    auto val = [&]() -> std::string {
      if (i + 1 >= argc) {
        usage();
        std::exit(2);
      }
      return argv[++i];
    };
    if (a == "-lef") lefs.push_back(val());
    else if (a == "-def") def_in = val();
    else if (a == "-out") def_out = val();
    else if (a == "-eval") eval = val();
    else if (a == "-dump_nets") dump_nets = val();
    else if (a == "-density") gp.target_density = std::stod(val());
    else if (a == "-bins") gp.bins = std::stoi(val());
    else if (a == "-overflow") gp.stop_overflow = std::stod(val());
    else if (a == "-seed") gp.seed = unsigned(std::stoul(val()));
    else if (a == "-no_detail") detail = false;
    else if (a == "-gpu") gp.gpu = true;
    else if (a == "-gpu_fp64") gp.gpu = gp.gpu_fp64 = true;
    else if (a == "-profile") gp.profile = true;
    else if (a == "-max_iters") gp.max_iters = std::stoi(val());
    else if (a == "-quiet") gp.verbose = false;
    else if (a == "-lib") libs.push_back(val());
    else if (a == "-verilog") verilog = val();
    else if (a == "-top") top = val();
    else if (a == "-sdc") sdc = val();
    else if (a == "-td") td = true;
    else if (a == "-path") paths = true;
    else if (a == "-cap_per_um") cap_per_um = std::stod(val());
    else if (a == "-rc_k") rc_k = std::stod(val());
    else if (a == "-route_supply") route_supply = std::stod(val());
    else if (a == "-r_per_um") r_per_um = std::stod(val());
    else if (a == "-preroute_obs") bopt.preroute_obs_layers.push_back(val());
    else if (a == "-pin_obs") bopt.pin_obs_layers.push_back(val());
    else if (a == "-pin_obs_margin") bopt.pin_obs_margin = std::stod(val());
    else if (a == "-route_layers") {
      route_lo = std::stoi(val());
      route_hi = std::stoi(val());
    } else if (a == "-route_derate") route_derate = std::stod(val());
    else if (a == "-inflate") inflate = true;
    else if (a == "-fof") fof = true;
    else if (a == "-pin_repair_local") pin_local = true;
    else if (a == "-scandef") scandef_in = val();
    else if (a == "-scan_enable") scan_enable = val();
    else if (a == "-scan_reorder") scan_reorder = true;
    else if (a == "-scan_within") scan_reorder = scan_within = true;
    else if (a == "-scan_keep") scan_keep = true;
    else if (a == "-scandef_out") scandef_out = val();
    else if (a == "-scan_eco") scan_eco = val();
    else if (a == "-saif") saif = val();
    else if (a == "-saif_scope") saif_scope = val();
    else if (a == "-power") power = true;
    else if (a == "-power_beta") power_beta = std::stod(val());
    else if (a == "-power_wmax") power_wmax = std::stod(val());
    else {
      usage();
      return 2;
    }
  }
  if (lefs.empty() || def_in.empty() || (def_out.empty() && eval.empty())) {
    usage();
    return 2;
  }
  bool timing = !verilog.empty();
  if (power && saif.empty()) {
    std::cerr << "-power needs -saif\n";
    return 2;
  }
  if (td && !timing) {
    std::cerr << "-td needs -lib, -verilog, -top and -sdc\n";
    return 2;
  }
  try {
    auto t0 = std::chrono::steady_clock::now();
    Lef lef;
    for (const auto& f : lefs) lef.read_text(sta::read_file(f), f);
    Def def = read_def(sta::read_file(def_in), def_in);
    ScanDef sdef;
    if (!scandef_in.empty()) {
      sdef = read_scandef(sta::read_file(scandef_in), scandef_in);
      if (!scan_keep) {  // place without the scan connections, as Innovus place_global_ignore_scan
        ScanIgnore ig = scan_ignore(def, sdef, scan_enable);
        bopt.ignore_pins = ig.pins;
        bopt.ignore_nets = ig.nets;
        std::printf("scan: %zu chains; placement ignores %zu scan inputs and %zu scan-enable nets\n",
                    sdef.chains.size(), ig.pins.size(), ig.nets.size());
      }
    }
    Db db = build_db(lef, def, bopt);
    std::printf("design %s: %zu movable cells, %zu nets, %zu pins, %zu rows, core %.1f x %.1f um\n",
                def.design.c_str(), db.movable.size(), db.nets.size(), db.pins.size(), db.rows.size(),
                db.core.w() / double(db.dbu), db.core.h() / double(db.dbu));

    // switching activity: net toggle rates, and (with -power) net weights
    std::vector<double> rate;
    if (!saif.empty()) {
      Activity act = read_saif(sta::read_file(saif), saif_scope, saif);
      PowerWeights pw;
      if (power) {
        pw = set_power_weights(db, lef, def, act, power_beta, power_wmax);
      } else {
        Db probe = db;  // rates only, weights unchanged
        pw = set_power_weights(probe, lef, def, act, 0, 1);
      }
      rate = pw.rate;
      std::printf("activity %s: %.0f ns, %d nets matched, %d without activity, %d clock nets; mean %.4f toggles/ns",
                  saif.c_str(), act.duration, pw.matched, pw.missing, pw.clock, pw.mean_rate);
      if (power) std::printf("; power weights beta %.2f, max %.2f", power_beta, pw.max_weight);
      std::printf("\n");
    }
    auto report_switched = [&]() {
      if (!rate.empty())
        std::printf("switched wirelength (toggle rate x HPWL, no clock nets): %.6g toggles/ns*um\n",
                    switched_wirelength(db, rate));
    };

    std::unique_ptr<TimingModel> tm;
    if (timing) {
      TimingSetup ts{libs, verilog, top, sdc, cap_per_um, rc_k, r_per_um};
      tm = std::make_unique<TimingModel>(ts, db);
    }
    auto report_congestion = [&]() {
      CongestionMap m = rudy(db, 4 * db.row_h / double(db.dbu), route_supply);
      std::printf("congestion (RUDY, %.2f um bins): peak %.3f, p99 %.3f, mean %.3f um/um^2", m.bin_um, m.peak, m.p99,
                  m.mean);
      if (route_supply > 0) std::printf(", %.2f%% of bins over supply %.3f", 100 * m.over, route_supply);
      std::printf("\n");
      if (route_hi > 0) {
        RouteMap r = route_map(db, 4 * db.row_h / double(db.dbu), route_lo, route_hi, 500, route_derate);
        std::printf("routing demand vs supply (metal%d-%d, %.2f um bins): %.2f%% H / %.2f%% V bins over, excess %.2f%%, "
                    "peak ratio %.2f\n",
                    route_lo, route_hi, r.bin_um, 100 * r.over_h, 100 * r.over_v, 100 * r.excess, r.peak);
      }
      if (fof)
        std::printf("density penalty f_of (limit %.3f): %.4f\n", gp.target_density,
                    density_overflow(db, gp.target_density));
    };
    // scan report and (optionally) reorder at the current positions
    auto scan_step = [&]() {
      if (scandef_in.empty()) return;
      Scan sc = build_scan(lef, def, db, sdef);
      size_t nf = sc.flops.size();
      std::printf("scan: %zu flops in %zu chains, scan wire (hop distance) %.1f um in the netlist order\n", nf,
                  sc.order.size(), sc.total_length(db) / double(db.dbu));
      if (!scan_reorder) return;
      ReorderOptions ro;
      ro.across_chains = !scan_within;
      ReorderResult r = reorder_scan(db, sc, ro);
      std::printf("scan reorder (%s): %.1f -> %.1f um (%.1f%%), %d flops moved between chains, %.2f s\n",
                  scan_within ? "within chains" : "across chains", r.before / double(db.dbu), r.after / double(db.dbu),
                  100.0 * (r.after - r.before) / r.before, r.moved_between_chains, r.seconds);
      for (size_t k = 0; k < sc.order.size(); ++k) {
        size_t n = 0;
        for (const auto& b : sc.order[k].blocks) n += b.size();
        std::printf("  chain %s: %zu flops, %.1f um\n", sc.def.chains[k].name.c_str(), n,
                    sc.chain_length(db, int(k)) / double(db.dbu));
      }
      if (!scandef_out.empty()) std::ofstream(scandef_out) << scandef_for_order(sc);
      if (!scan_eco.empty()) std::ofstream(scan_eco) << innovus_eco(def, sc);
    };
    if (!eval.empty()) {
      Def placed = read_def(sta::read_file(eval), eval);
      std::unordered_map<std::string, const DefComp*> pos;
      // match names unescaped: Innovus writes h0b\/x for the flat instance h0b/x
      for (const DefComp& m : placed.comps) pos[def_unescape(m.name)] = &m;
      size_t missing = 0;
      for (Cell& c : db.cells) {
        if (c.comp < 0 || c.fixed) continue;
        auto it = pos.find(def_unescape(c.name));
        if (it == pos.end() || it->second->status.empty()) {
          ++missing;
          continue;
        }
        c.x = double(it->second->x);
        c.y = double(it->second->y);
        c.flip = it->second->orient == "FS" || it->second->orient == "S";
      }
      if (!dump_nets.empty()) {
        std::ofstream f(dump_nets);
        f << "net\tpins\thpwl_um\tmst_um\n";
        for (size_t n = 0; n < db.nets.size(); ++n)
          f << db.nets[n].name << "\t" << db.nets[n].pins.size() << "\t" << db.net_hpwl(int(n)) / double(db.dbu) << "\t"
            << (db.nets[n].pins.size() <= 2000 ? db.net_mst(int(n)) / double(db.dbu) : 0.0) << "\n";
      }
      std::string bad = check_legal(db);
      std::printf("eval %s: %zu cells not placed in it, hpwl %.6g um, legal: %s\n", eval.c_str(), missing,
                  db.hpwl() / double(db.dbu), bad.empty() ? "yes" : bad.c_str());
      report_congestion();
      report_switched();
      if (tm) {
        TimingSummary s = tm->analyze(db);
        std::printf("timing (sta-engine, estimated wire caps): setup WNS %.1f ps, TNS %.1f ps, %d violating\n", s.wns,
                    s.tns, s.violating);
        if (paths) std::printf("%s", tm->worst_path().c_str());
      }
      scan_step();
      return 0;
    }
    if (td) {
      gp.checkpoints = {0.79, 0.64, 0.49, 0.29, 0.21, 0.15};
      gp.on_checkpoint = [&](Db& d, double tau) {
        TimingSummary s = tm->update_net_weights(d);
        std::printf("  timing @ overflow %.2f: WNS %.1f ps, TNS %.1f ps, %d nets reweighted\n", tau, s.wns, s.tns,
                    s.reweighted);
      };
    }
    if (inflate) {
      if (route_hi <= 0) {
        route_lo = 2;
        for (const Db::RouteLayer& l : db.route_layers) route_hi = std::max(route_hi, l.metal);
      }
      gp.inflate_at = {0.30, 0.25, 0.20, 0.15};
      gp.inflate = [&](const Db& d, std::vector<double>& fac) {
        RouteMap r = route_map(d, 4 * d.row_h / double(d.dbu), route_lo, route_hi, 500, route_derate);
        const double u = double(d.dbu);
        for (int c : d.movable) {
          const Cell& cell = d.cells[size_t(c)];
          int bx = std::clamp(int(((cell.x + cell.w / 2) - d.core.xl) / u / r.bw), 0, r.nx - 1);
          int by = std::clamp(int(((cell.y + cell.h / 2) - d.core.yl) / u / r.bh), 0, r.ny - 1);
          double q = r.ratio(size_t(by) * size_t(r.nx) + size_t(bx));
          if (q > 1) fac[size_t(c)] = std::min(std::pow(q, 2.33), 2.5);
        }
        if (gp.verbose)
          std::printf("  routing: %.2f%% H / %.2f%% V bins over supply, excess %.2f%%, peak ratio %.2f\n",
                      100 * r.over_h, 100 * r.over_v, 100 * r.excess, r.peak);
      };
    }
    GpResult g = global_place(db, gp);
    if (gp.profile)
      std::printf("profile (%s): Nesterov %.3f s over %d iterations = %.2f ms/iter; wirelength %.3f s, density %.3f s, "
                  "DCT %.3f s\n",
                  g.device.c_str(), g.nesterov_seconds, g.iters, 1e3 * g.nesterov_seconds / std::max(1, g.iters),
                  g.t_wl, g.t_density, g.t_dct);
    LegalResult l = legalize(db);
    double hp_legal = db.hpwl();
    std::printf("legalize: %d failed, avg displacement %.3f um, max %.3f um, hpwl %.5g um, %.2f s\n", l.failed,
                l.avg_disp / double(db.dbu), l.max_disp / double(db.dbu), hp_legal / double(db.dbu), l.seconds);
    if (l.failed) throw std::runtime_error("legalization failed for some cells");
    if (!db.pin_obs.empty()) {
      int bad_pins = 0;
      int moved = repair_pin_access(db, &bad_pins, pin_local);
      std::printf("pin access: %d cells moved off pin obstructions, %d without a position, hpwl %.5g um\n", moved,
                  bad_pins, db.hpwl() / double(db.dbu));
      if (bad_pins) throw std::runtime_error("no pin-clear position for some cells");
    }
    if (detail) {
      DpOptions dp;
      dp.verbose = gp.verbose;
      DpResult r = detailed_place(db, dp);
      std::printf("detailed: hpwl %.5g -> %.5g um (%.2f%%), %.2f s\n", r.hpwl_before / double(db.dbu),
                  r.hpwl_after / double(db.dbu), 100.0 * (r.hpwl_after - r.hpwl_before) / r.hpwl_before, r.seconds);
    }
    std::string bad = check_legal(db);
    if (!bad.empty()) throw std::runtime_error("placement is not legal: " + bad);
    std::printf("legal: yes\n");
    report_congestion();
    report_switched();
    if (tm) {
      TimingSummary s = tm->analyze(db);
      std::printf("timing (sta-engine, estimated wire caps): setup WNS %.1f ps, TNS %.1f ps, %d violating\n", s.wns,
                  s.tns, s.violating);
    }
    scan_step();
    std::ofstream(def_out) << write_def(def, placed_comps(db, def));
    std::printf("hpwl %.6g um, global %.1f s (%d iterations), total %.1f s -> %s\n", db.hpwl() / double(db.dbu),
                g.seconds, g.iters, since(t0), def_out.c_str());
  } catch (const std::exception& e) {
    std::cerr << "error: " << e.what() << "\n";
    return 1;
  }
  return 0;
}
