// placer: command-line driver.
//
//   placer -lef cells.lef [-lef ...] -def floorplan.def -out placed.def
//          [-density 1.0] [-bins N] [-overflow 0.1] [-no_detail] [-seed N] [-quiet]
//          [-gpu | -gpu_fp64] [-profile]  Nesterov loop on the GPU (make GPU=1); phase timers
//          [-preroute_obs LAYER]...   power wires on LAYER are placement obstructions
//          [-pin_obs LAYER]...        power wires on LAYER must not cover a signal pin
//          timing-driven (uses sta-engine):
//          [-lib a.lib ...] [-verilog net.v -top top -sdc c.sdc] [-td] [-cap_per_um fF] [-rc_k K]
//   placer -lef ... -def floorplan.def -eval placed.def [timing options]
//          scores another tool's placement (cell positions from placed.def,
//          nets from floorplan.def): HPWL, legality, timing. -dump_nets f.tsv
//          writes each net's pin count and HPWL.
#include <algorithm>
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
#include "legal.h"
#include "lefdef.h"
#include "timing.h"
#include "util.h"  // sta-engine: read_file (.gz aware)

using namespace pl;

namespace {

void usage() {
  std::cerr << "usage: placer -lef <cells.lef>... -def <floorplan.def> -out <placed.def>\n"
               "              [-density D] [-bins N] [-overflow T] [-no_detail] [-seed N] [-quiet] [-gpu|-gpu_fp64] [-profile]\n"
               "              [-preroute_obs LAYER]... [-pin_obs LAYER]... [-route_supply S]\n"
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
  if (td && !timing) {
    std::cerr << "-td needs -lib, -verilog, -top and -sdc\n";
    return 2;
  }
  try {
    auto t0 = std::chrono::steady_clock::now();
    Lef lef;
    for (const auto& f : lefs) lef.read_text(sta::read_file(f), f);
    Def def = read_def(sta::read_file(def_in), def_in);
    Db db = build_db(lef, def, bopt);
    std::printf("design %s: %zu movable cells, %zu nets, %zu pins, %zu rows, core %.1f x %.1f um\n",
                def.design.c_str(), db.movable.size(), db.nets.size(), db.pins.size(), db.rows.size(),
                db.core.w() / double(db.dbu), db.core.h() / double(db.dbu));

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
    };
    if (!eval.empty()) {
      Def placed = read_def(sta::read_file(eval), eval);
      std::unordered_map<std::string, const DefComp*> pos;
      for (const DefComp& m : placed.comps) pos[m.name] = &m;
      size_t missing = 0;
      for (Cell& c : db.cells) {
        if (c.comp < 0 || c.fixed) continue;
        auto it = pos.find(c.name);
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
      if (tm) {
        TimingSummary s = tm->analyze(db);
        std::printf("timing (sta-engine, estimated wire caps): setup WNS %.1f ps, TNS %.1f ps, %d violating\n", s.wns,
                    s.tns, s.violating);
        if (paths) std::printf("%s", tm->worst_path().c_str());
      }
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
      int moved = repair_pin_access(db, &bad_pins);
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
    if (tm) {
      TimingSummary s = tm->analyze(db);
      std::printf("timing (sta-engine, estimated wire caps): setup WNS %.1f ps, TNS %.1f ps, %d violating\n", s.wns,
                  s.tns, s.violating);
    }
    std::ofstream(def_out) << write_def(def, placed_comps(db, def));
    std::printf("hpwl %.6g um, global %.1f s (%d iterations), total %.1f s -> %s\n", db.hpwl() / double(db.dbu),
                g.seconds, g.iters, since(t0), def_out.c_str());
  } catch (const std::exception& e) {
    std::cerr << "error: " << e.what() << "\n";
    return 1;
  }
  return 0;
}
