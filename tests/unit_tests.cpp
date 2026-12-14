// Unit tests on a small hand-written LEF/DEF: readers, writer, legalizer,
// detailed placement and the full flow on a chain of cells; and on a small
// ISPD 2015 style design: technology LEF, edge types, fence regions, layer
// blockages, routing supply and the contest density penalty.
#include <cmath>
#include <cstdio>
#include <functional>
#include <map>
#include <algorithm>
#include <numeric>
#include <set>
#include <random>
#include <sstream>
#include <string>

#include "congestion.h"
#include "db.h"
#include "gp.h"
#include "legal.h"
#include "power.h"
#include "scan.h"
#include "lefdef.h"

using namespace pl;

static int g_checks = 0, g_fail = 0;
#define CHECK(c)                                                         \
  do {                                                                   \
    ++g_checks;                                                          \
    if (!(c)) {                                                          \
      ++g_fail;                                                          \
      std::printf("  FAIL %s:%d: %s\n", __FILE__, __LINE__, #c);         \
    }                                                                    \
  } while (0)
#define CHECK_NEAR(a, b) CHECK(std::abs(double(a) - double(b)) < 1e-6)

static void run(const char* name, const std::function<void()>& f) {
  int before = g_fail;
  try {
    f();
  } catch (const std::exception& e) {
    ++g_fail;
    std::printf("  FAIL exception: %s\n", e.what());
  }
  std::printf("%s %s\n", g_fail == before ? "ok  " : "FAIL", name);
}

static const char* kLef = R"(
VERSION 5.8 ;
MACRO INV
  CLASS CORE ;
  ORIGIN 0 0 ;
  SIZE 0.432 BY 1.08 ;
  SITE core ;
  PIN A
    DIRECTION INPUT ;
    USE SIGNAL ;
    PORT
      LAYER M1 ;
        RECT 0.05 0.2 0.15 0.8 ;
    END
  END A
  PIN Y
    DIRECTION OUTPUT ;
    USE SIGNAL ;
    PORT
      LAYER M1 ;
        RECT 0.25 0.2 0.35 0.6 ;
        RECT 0.25 0.6 0.35 0.8 ;
    END
  END Y
  PIN VDD
    DIRECTION INOUT ;
    USE POWER ;
    PORT
      LAYER M1 ;
        RECT 0 1.0 0.432 1.08 ;
    END
  END VDD
  OBS
    LAYER M1 ;
      RECT 0 0 0.1 0.1 ;
  END
END INV
MACRO TAP
  CLASS CORE WELLTAP ;
  SIZE 0.216 BY 1.08 ;
END TAP
END LIBRARY
)";

// 10 rows x 50 sites (216 DBU) = 10800 x 10800 DBU, alternating N / FS.
// in -> u0 -> u1 -> ... -> u{n-1} -> out, one fixed tap, one blockage.
static std::string make_def(int n) {
  std::ostringstream o;
  o << "VERSION 5.8 ;\nDESIGN chain ;\nUNITS DISTANCE MICRONS 1000 ;\nDIEAREA ( 0 0 ) ( 10800 10800 ) ;\n";
  for (int r = 0; r < 10; ++r)
    o << "ROW ROW_" << r << " core 0 " << r * 1080 << (r % 2 ? " FS" : " N") << " DO 50 BY 1 STEP 216 0 ;\n";
  o << "PINS 2 ;\n- in + NET n0 + DIRECTION INPUT + USE SIGNAL\n  + LAYER M3 ( -10 0 ) ( 10 50 )\n"
       "  + PLACED ( 0 5400 ) E ;\n- out + NET n"
    << n << " + DIRECTION OUTPUT + USE SIGNAL + PLACED ( 10800 5400 ) W ;\nEND PINS\n";
  o << "COMPONENTS " << n + 1 << " ;\n";
  for (int i = 0; i < n; ++i) o << "- u" << i << " INV ;\n";
  o << "- tap\\[0\\] TAP + SOURCE DIST + FIXED ( 5400 4320 ) N ;\nEND COMPONENTS\n";
  o << "BLOCKAGES 1 ;\n   - PLACEMENT RECT ( 0 0 ) ( 432 10800 ) ;\nEND BLOCKAGES\n";
  o << "SPECIALNETS 1 ;\n- VDD ( * VDD ) + ROUTED M1 288 + SHAPE STRIPE ( 0 0 ) ( 10800 * )\n"
       "    NEW M3 50 + SHAPE STRIPE ( 2044 0 ) ( * 10800 )\n    NEW M2 0 + SHAPE STRIPE ( 176 0 ) M2_M1_1 ;\n"
       "END SPECIALNETS\n";
  o << "NETS " << n + 1 << " ;\n";
  for (int i = 0; i <= n; ++i) {
    o << "- n" << i;
    o << (i == 0 ? " ( PIN in )" : " ( u" + std::to_string(i - 1) + " Y )");
    o << (i == n ? " ( PIN out )" : " ( u" + std::to_string(i) + " A )");
    o << " + USE SIGNAL ;\n";
  }
  o << "END NETS\nEND DESIGN\n";
  return o.str();
}


// Power-driven placement: SAIF reader, clock nets, activity weights.
static void power_tests() {
  const char* saif = R"(/* VCS style header */
(SAIFILE
(SAIFVERSION "2.0") (DIRECTION "backward") (DESIGN ) (DIVIDER / )
(TIMESCALE 10 ps) (DURATION 100000)
(INSTANCE tb
  (INSTANCE dut
    (NET
      (n0 (T0 1) (T1 2) (TX 0) (TC 100) (IG 0))
      (n1 (TC 300))
      (n2 (T0 5) (TC 0))
      (n3 (TC 200))
    )
    (INSTANCE sub (NET (x\[1\] (TC 7))))
  )
  (NET (n4 (TC 9999)))
))
)";
  run("SAIF: toggle counts under the scope, time scale, escapes", [&] {
    Activity a = read_saif(saif, "tb.dut", "t.saif");
    CHECK_NEAR(a.duration, 1000);  // 100000 x 10 ps
    CHECK(a.toggles.size() == 5);
    CHECK_NEAR(a.rate("n1"), 0.3);
    CHECK_NEAR(a.rate("n2"), 0);
    CHECK_NEAR(a.rate("sub/x[1]"), 0.007);
    CHECK(a.rate("n4") < 0);  // outside the scope
    Activity b = read_saif(saif, "", "t.saif");  // first instance with nets: tb/dut
    CHECK(b.toggles.size() == 5 && b.toggles.count("n0") == 1);
    Activity c = read_saif(saif, "tb", "t.saif");
    CHECK(c.toggles.count("n4") == 1 && c.toggles.count("dut/n3") == 1);
    bool threw = false;
    try {
      read_saif("(SAIFILE (DURATION 10) (INSTANCE tb (NET (a (TC 1)))))", "tb/none", "t.saif");
    } catch (const std::exception&) {
      threw = true;
    }
    CHECK(threw);
  });
  run("power weights: blend of 1 and toggle rate, cap, clock nets left at 1", [&] {
    Lef lef;
    lef.read_text(kLef, "t.lef");
    Def def = read_def(make_def(4), "t.def");  // nets n0..n4
    Db db = build_db(lef, def);
    Activity a = read_saif(saif, "tb/dut", "t.saif");
    PowerWeights pw = set_power_weights(db, lef, def, a, 0.5, 4.0);
    CHECK(pw.matched == 4 && pw.missing == 1 && pw.clock == 0);
    CHECK_NEAR(pw.mean_rate, 0.15);
    std::map<std::string, double> w;
    for (const Net& n : db.nets) w[n.name] = n.weight;
    CHECK_NEAR(w["n0"], 0.5 + 0.5 * 0.1 / 0.15);
    CHECK_NEAR(w["n1"], 1.5);
    CHECK_NEAR(w["n2"], 0.5);
    CHECK_NEAR(w["n4"], 1);  // no activity: unchanged
    double sw = 0;
    for (size_t n = 0; n < db.nets.size(); ++n) sw += pw.rate[n] * db.net_hpwl(int(n));
    CHECK_NEAR(switched_wirelength(db, pw.rate), sw / 1000.0);
    Db db2 = build_db(lef, def);
    set_power_weights(db2, lef, def, a, 1.0, 1.5);
    for (const Net& n : db2.nets)
      if (n.name == "n1") CHECK_NEAR(n.weight, 1.5);  // 2.0 capped
    // A pins as clock pins: every net that reaches an A pin is a clock net
    std::string text = kLef;
    size_t at = text.find("USE SIGNAL");
    text.replace(at, 10, "USE CLOCK");
    Lef lc;
    lc.read_text(text, "tc.lef");
    CHECK(lc.macros.at("INV").pins[0].clock && !lc.macros.at("INV").pins[1].clock);
    Db db3 = build_db(lc, def);
    std::vector<bool> clk = clock_nets(db3, lc, def);
    int nclk = 0;
    for (size_t n = 0; n < db3.nets.size(); ++n) nclk += clk[n];
    CHECK(nclk == 4);
    bool threw = false;  // the only non-clock net, n4, has no activity
    try {
      set_power_weights(db3, lc, def, a, 0.5, 4.0);
    } catch (const std::exception&) {
      threw = true;
    }
    CHECK(threw);
  });
}

// ISPD 2015 style inputs: technology LEF with routing layers and an edge
// spacing table, cells with edge types, a fixed block with OBS.
static const char* kTechLef = R"(
VERSION 5.8 ;
UNITS
  DATABASE MICRONS 1000 ;
END UNITS
PROPERTYDEFINITIONS
  MACRO LEF58_EDGETYPE STRING ;
  LIBRARY LEF58_CELLEDGESPACINGTABLE STRING
"CELLEDGESPACINGTABLE
  EDGETYPE 1 1 0.400
  EDGETYPE 1 2 0.400
  EDGETYPE 2 2 0.000 ; " ;
END PROPERTYDEFINITIONS
SITE core
  CLASS CORE ;
  SIZE 0.2 BY 2.0 ;
END core
LAYER metal1
  TYPE ROUTING ;
  DIRECTION HORIZONTAL ;
  PITCH 0.200 ;
  WIDTH 0.1 ;
END metal1
LAYER via1
  TYPE CUT ;
END via1
LAYER metal2
  TYPE ROUTING ;
  DIRECTION VERTICAL ;
  PITCH 0.200 ;
  WIDTH 0.1 ;
END metal2
LAYER metal3
  TYPE ROUTING ;
  DIRECTION HORIZONTAL ;
  PITCH 0.400 ;
  WIDTH 0.2 ;
END metal3
VIA via12 DEFAULT
  LAYER metal1 ;
    RECT -0.05 -0.05 0.05 0.05 ;
END via12
END LIBRARY
)";

static const char* kCellLef = R"(
VERSION 5.8 ;
MACRO E1
  PROPERTY LEF58_EDGETYPE "
    EDGETYPE LEFT 1 ;
    EDGETYPE RIGHT 1 ;
  " ;
  CLASS CORE ;
  SIZE 0.8 BY 2.0 ;
  PIN A
    DIRECTION INPUT ;
    PORT
      LAYER metal1 ;
        RECT 0.1 0.6 0.2 1.4 ;
    END
  END A
  PIN Y
    DIRECTION OUTPUT ;
    PORT
      LAYER metal1 ;
        RECT 0.5 0.6 0.6 1.4 ;
    END
  END Y
END E1
MACRO E2
  PROPERTY LEF58_EDGETYPE "
    EDGETYPE LEFT 2 ;
    EDGETYPE RIGHT 2 ;
  " ;
  CLASS CORE ;
  SIZE 0.8 BY 2.0 ;
  PIN A
    DIRECTION INPUT ;
    PORT
      LAYER metal1 ;
        RECT 0.1 0.6 0.2 1.4 ;
    END
  END A
  PIN Y
    DIRECTION OUTPUT ;
    PORT
      LAYER metal1 ;
        RECT 0.5 0.6 0.6 1.4 ;
    END
  END Y
END E2
MACRO BLK
  CLASS BLOCK ;
  SIZE 8 BY 8 ;
  PIN P
    DIRECTION INPUT ;
    PORT
      LAYER metal2 ;
        RECT 0 3.9 0.1 4.1 ;
    END
  END P
  OBS
    LAYER metal1 ;
      RECT 0 0 8 8 ;
    LAYER metal2 ;
      RECT 0 0 8 8 ;
  END
END BLK
END LIBRARY
)";

// 20 rows x 200 sites (0.2 um) = 40 x 40 um. Cells f0..f9 in fence region
// fr (x 0-10 um, y 30-40 um), c0..c29 elsewhere; a fixed block, a placement
// blockage, a metal3 blockage and a metal2 power stripe.
static std::string make_ispd_def() {
  std::ostringstream o;
  o << "VERSION 5.8 ;\nDESIGN t15 ;\nUNITS DISTANCE MICRONS 1000 ;\nDIEAREA ( 0 0 ) ( 40000 40000 ) ;\n";
  for (int r = 0; r < 20; ++r)
    o << "ROW R" << r << " core 0 " << r * 2000 << (r % 2 ? " FS" : " N") << " DO 200 BY 1 STEP 200 0 ;\n";
  o << "COMPONENTS 41 ;\n";
  for (int i = 0; i < 10; ++i) o << "- f" << i << " " << (i % 2 ? "E1" : "E2") << " ;\n";
  for (int i = 0; i < 30; ++i) o << "- c" << i << " " << (i % 3 ? "E2" : "E1") << " ;\n";
  o << "- blk BLK + FIXED ( 30000 4000 ) N ;\nEND COMPONENTS\n";
  o << "BLOCKAGES 2 ;\n   - PLACEMENT RECT ( 20000 20000 ) ( 24000 24000 ) ;\n"
       "   - LAYER metal3 RECT ( 0 0 ) ( 10000 10000 ) ;\nEND BLOCKAGES\n";
  o << "SPECIALNETS 1 ;\n- VDD ( * VDD ) + ROUTED metal2 580 + SHAPE STRIPE ( 15000 0 ) ( * 40000 ) ;\n"
       "END SPECIALNETS\n";
  o << "REGIONS 1 ;\n   - fr ( 0 30000 ) ( 10000 40000 ) + TYPE FENCE ;\nEND REGIONS\n";
  // a chain f0 -> ... -> f9 -> c0 -> ... -> c29 -> blk
  o << "NETS 40 ;\n";
  std::vector<std::string> cells;
  for (int i = 0; i < 10; ++i) cells.push_back("f" + std::to_string(i));
  for (int i = 0; i < 30; ++i) cells.push_back("c" + std::to_string(i));
  for (size_t i = 0; i < cells.size(); ++i) {
    o << "- n" << i << " ( " << cells[i] << " Y ) ";
    o << (i + 1 < cells.size() ? "( " + cells[i + 1] + " A )" : "( blk P )") << " ;\n";
  }
  o << "END NETS\nGROUPS 1 ;\n   - fg f*\n      + REGION fr ;\nEND GROUPS\nEND DESIGN\n";
  return o.str();
}

static void ispd_tests() {
  run("glob patterns and metal layer names", [] {
    CHECK(glob_match("h0b/*", "h0b/u1/x"));
    CHECK(!glob_match("h0b/*", "h0a/u1"));
    CHECK(glob_match("f?", "f3") && !glob_match("f?", "f13"));
    CHECK(glob_match("*", "") && glob_match("a*b*c", "aXXbYc") && !glob_match("a*b*c", "aXXbY"));
    CHECK(metal("metal2") == 2 && metal("M3") == 3 && metal("m10") == 10);
    CHECK(metal("via1") == 0 && metal("poly") == 0);
  });

  Lef lef;
  lef.read_text(kTechLef, "tech.lef");
  lef.read_text(kCellLef, "cells.lef");
  run("technology LEF: routing layers, edge spacing table; edge types and OBS", [&] {
    int routing = 0;
    for (const LefLayer& l : lef.layers) routing += l.routing;
    CHECK(routing == 3);
    const LefLayer* m2 = lef.layer("metal2");
    CHECK(m2 && m2->routing && !m2->horizontal && std::abs(m2->pitch - 0.2) < 1e-9);
    const LefLayer* m3 = lef.layer("metal3");
    CHECK(m3 && m3->horizontal && std::abs(m3->pitch - 0.4) < 1e-9);
    CHECK(lef.edge_spacing.size() == 3);
    CHECK(std::abs(lef.edge_space(1, 2) - 0.4) < 1e-9 && std::abs(lef.edge_space(2, 1) - 0.4) < 1e-9);
    CHECK(lef.edge_space(2, 2) == 0);
    CHECK(lef.macros.at("E1").edge_left == 1 && lef.macros.at("E1").edge_right == 1);
    CHECK(lef.macros.at("E2").edge_left == 2);
    CHECK(lef.macros.at("BLK").obs.size() == 2 && lef.macros.at("BLK").cls == "BLOCK");
  });

  Def def = read_def(make_ispd_def(), "t15.def");
  run("DEF: regions, groups, layer blockages", [&] {
    CHECK(def.regions.size() == 1 && def.regions[0].name == "fr" && def.regions[0].type == "FENCE");
    CHECK(def.regions[0].rects.size() == 1 && def.regions[0].rects[0].yl == 30000);
    CHECK(def.groups.size() == 1 && def.groups[0].region == "fr" && def.groups[0].patterns.size() == 1);
    CHECK(def.place_blockages.size() == 1);
    CHECK(def.route_blockages.size() == 1 && def.route_blockages[0].layer == "metal3");
  });

  run("DEF: special-net RECT and POLYGON shapes (Innovus output)", [&] {
    std::string text = make_ispd_def();
    const std::string from = "- VDD ( * VDD ) + ROUTED metal2 580";
    const size_t at = text.find(from);
    CHECK(at != std::string::npos);
    text.replace(at, from.size(),
                 "- VDD ( * VDD ) + ROUTED + RECT metal5 ( 1000 2000 ) ( 1900 2045 )\n"
                 "  NEW + SHAPE STRIPE + POLYGON metal4 ( 0 0 ) ( 300 0 ) ( 300 * ) ( 0 500 )\n"
                 "  NEW metal2 580");
    Def d = read_def(text, "t15r.def");
    CHECK(d.special_wires.size() == 3);
    if (d.special_wires.size() == 3) {
      CHECK(d.special_wires[0].layer == "metal5" && d.special_wires[0].r.xl == 1000 &&
            d.special_wires[0].r.yh == 2045);
      CHECK(d.special_wires[1].layer == "metal4" && d.special_wires[1].r.xh == 300 &&
            d.special_wires[1].r.yh == 500);
      CHECK(d.special_wires[2].layer == "metal2" && d.special_wires[2].r.xl == 15000 - 290);
    }
  });

  run("db: fence cells and segments, edge pads, routing layers and obstructions", [&] {
    Db db = build_db(lef, def);
    int in = 0;
    for (const Cell& c : db.cells)
      if (c.comp >= 0 && !c.fixed) in += c.region == 0;
    CHECK(in == 10);
    CHECK(db.cells[0].region == 0 && db.cells[10].region == -1);
    // rows 15-19 (y 30-40 um) start with a fence segment x 0-10 um
    bool fence_seg = false, plain_seg = true;
    for (const Row& r : db.rows)
      for (const Segment& s : r.segs) {
        if (r.y >= 30000 && s.region == 0) fence_seg = fence_seg || (s.xl == 0 && s.xh == 10000);
        if (r.y < 30000) plain_seg = plain_seg && s.region == -1;
      }
    CHECK(fence_seg && plain_seg);
    std::vector<double> pl, pr;
    edge_pads(db, pl, pr);
    CHECK(pl[1] == 400 && pr[1] == 400);  // f1 is E1: type 1 needs 0.4 um to anything typed
    CHECK(pl[0] == 0 && pr[0] == 0);      // f0 is E2
    CHECK(db.edge_gap(1, 3) == 400 && db.edge_gap(0, 2) == 0);
    CHECK(db.route_layers.size() == 3 && db.route_layers[1].metal == 2 && !db.route_layers[1].horizontal);
    // special wire (metal2), layer blockage (metal3), block OBS (metal1, metal2)
    int m1 = 0, m2 = 0, m3 = 0;
    for (const auto& [mt, r] : db.route_obs) m1 += mt == 1, m2 += mt == 2, m3 += mt == 3;
    CHECK(m1 == 1 && m2 == 2 && m3 == 1);
  });

  run("flow with fences and edge spacing: legal, fence cells inside, others out", [&] {
    Db db = build_db(lef, def);
    GpOptions g;
    g.target_density = 0.7;
    g.verbose = false;
    global_place(db, g);
    for (int c : db.movable) {  // global placement keeps fence cells in the fence box
      const Cell& cell = db.cells[size_t(c)];
      if (cell.region == 0) CHECK(cell.x >= -1 && cell.x + cell.w <= 10001 && cell.y >= 29999);
    }
    LegalResult l = legalize(db);
    CHECK(l.failed == 0);
    DpOptions dp;
    dp.verbose = false;
    detailed_place(db, dp);
    CHECK(check_legal(db).empty());
    bool ok = true;
    for (int c : db.movable) {
      const Cell& cell = db.cells[size_t(c)];
      bool inside = db.regions[0].contains(cell.x, cell.y, cell.x + cell.w, cell.y + cell.h);
      ok = ok && inside == (cell.region == 0);
    }
    CHECK(ok);
  });

  run("check_legal reports edge spacing and fence violations", [&] {
    Db db = build_db(lef, def);
    GpOptions g;
    g.target_density = 0.7;
    g.verbose = false;
    global_place(db, g);
    legalize(db);
    CHECK(check_legal(db).empty());
    // put c0 (E1) right against c1 (E2) on row 0
    Cell& a = db.cells[10];
    Cell& b = db.cells[11];
    for (Cell& c : db.cells)
      if (c.comp >= 0 && !c.fixed && c.y == 0 && &c != &a && &c != &b) c.y = 2000 * 10;  // clear row 0 (rough)
    a.x = 1000, a.y = 0, a.flip = false;
    b.x = 1800, b.y = 0, b.flip = false;
    std::string bad = check_legal(db);
    CHECK(bad.find("edge spacing") != std::string::npos || bad.find("overlap") != std::string::npos);
    Db db2 = build_db(lef, def);
    global_place(db2, g);
    legalize(db2);
    // c2 into a free spot of the fence (top row, x 0-10 um)
    double fx = -1;
    for (double x = 0; x + 800 <= 10000 && fx < 0; x += 200) {
      bool free = true;
      for (const Cell& o : db2.cells)
        if (o.comp >= 0 && o.y == 38000 && o.x < x + 800 && o.x + o.w > x) free = false;
      if (free) fx = x;
    }
    CHECK(fx >= 0);
    db2.cells[12].x = fx, db2.cells[12].y = 38000, db2.cells[12].flip = db2.rows[19].flip;
    CHECK(check_legal(db2).find("fence") != std::string::npos);
  });

  run("routing supply map: blocked layers have no tracks; demand appears", [&] {
    Db db = build_db(lef, def);
    GpOptions g;
    g.target_density = 0.7;
    g.verbose = false;
    global_place(db, g);
    RouteMap m = route_map(db, 4.0, 2, 3);
    CHECK(m.nx == 10 && m.ny == 10);
    // bin (0,0): metal3 blocked, metal2 free -> no horizontal supply, 5 tracks/um vertical
    CHECK(m.sh[0] == 0 && std::abs(m.sv[0] - 5.0) < 1e-6);
    // bin over the block (x 30-38, y 4-12 um): metal2 covered, metal3 free
    size_t k = size_t(1) * size_t(m.nx) + 8;
    CHECK(m.sv[k] == 0 && std::abs(m.sh[k] - 2.5) < 1e-6);
    double d = 0;
    for (size_t i = 0; i < m.dh.size(); ++i) d += m.dh[i] + m.dv[i];
    CHECK(d > 0);
    RouteMap h = route_map(db, 4.0, 2, 3, 500, 0.5);
    CHECK(std::abs(h.sv[0] - 2.5) < 1e-6);
  });

  run("contest density penalty: zero when spread, positive for a pile", [&] {
    Db db = build_db(lef, def);
    GpOptions g;
    g.target_density = 0.7;
    g.verbose = false;
    global_place(db, g);
    legalize(db);
    CHECK(density_overflow(db, 0.9) < 0.05);
    for (int c : db.movable) {
      Cell& cell = db.cells[size_t(c)];
      if (cell.region < 0) cell.x = 12000, cell.y = 12000;
    }
    CHECK(density_overflow(db, 0.1) > 0.2);  // 48 um^2 in one 16 x 16 um bin
  });

  run("pin access: local repair clears a pin under a same-layer stripe", [&] {
    BuildOptions bo;
    bo.pin_obs_layers = {"metal2"};
    bo.pin_obs_margin = 0.2;
    Db db = build_db(lef, def, bo);
    // the block's metal2 OBS (x 30-38 um) and the stripe, each with the margin
    CHECK(db.pin_obs.size() == 2);
    CHECK(db.pin_obs[0].xl == 30000 - 200 && db.pin_obs[0].xh == 38000 + 200);
    CHECK(db.pin_obs[1].xl == 15000 - 290 - 200);
    GpOptions g;
    g.target_density = 0.7;
    g.verbose = false;
    global_place(db, g);
    legalize(db);
    // put c5 with its pins on the stripe's via room: M1 pin A at x 15.0-15.1
    Cell& c = db.cells[15];
    c.x = 14900;
    c.y = 10000;
    c.flip = false;
    for (Cell& o : db.cells)
      if (&o != &c && o.comp >= 0 && !o.fixed && o.y == 10000) o.y = 12000;  // rough: clear the row
    legalize(db);
    int failed = -1;
    repair_pin_access(db, &failed, true);
    CHECK(failed == 0);
    bool clear = true;
    for (int m : db.movable) {
      const Cell& x = db.cells[size_t(m)];
      clear = clear && db.pins_clear(m, x.x, x.y, x.flip);
    }
    CHECK(clear);
    CHECK(check_legal(db).empty());
  });
}

int main() {
  ispd_tests();
  power_tests();
  Lef lef;
  lef.read_text(kLef, "t.lef");

  run("lef: size, pin centers from the first port's shapes, power pins dropped", [&] {
    CHECK(lef.macros.size() == 2);
    const Macro& m = lef.macros.at("INV");
    CHECK_NEAR(m.w, 0.432);
    CHECK_NEAR(m.h, 1.08);
    CHECK(m.cls == "CORE");
    CHECK(m.pins.size() == 2);
    CHECK_NEAR(m.pins[0].x, 0.10);
    CHECK_NEAR(m.pins[0].y, 0.5);
    CHECK_NEAR(m.pins[1].x, 0.30);  // union of two rects
    CHECK_NEAR(m.pins[1].y, 0.5);
    CHECK(lef.macros.at("TAP").cls == "CORE WELLTAP");
  });

  run("def: rows, pins, components, blockages, nets; escapes", [&] {
    Def d = read_def(make_def(4), "t.def");
    CHECK(d.dbu == 1000 && d.design == "chain");
    CHECK(d.rows.size() == 10 && d.rows[1].orient == "FS" && d.rows[1].nx == 50 && d.rows[1].sx == 216);
    CHECK(d.pins.size() == 2 && d.pins[0].placed && d.pins[0].x == 0 && d.pins[0].y == 5400);
    CHECK(d.comps.size() == 5 && d.comps[0].status.empty() && d.comps[4].status == "FIXED");
    CHECK(d.place_blockages.size() == 1 && d.place_blockages[0].xh == 432);
    CHECK(d.nets.size() == 5 && d.nets[0].conns[0].comp == "PIN" && d.nets[0].conns[1].comp == "u0");
    CHECK(d.nets[0].use == "SIGNAL");
    CHECK(def_unescape("tap\\[0\\]") == "tap[0]");
  });

  run("db: segments cut by the tap and the blockage, pin offsets, HPWL", [&] {
    Def d = read_def(make_def(4), "t.def");
    Db db = build_db(lef, d);
    CHECK(db.movable.size() == 4);
    CHECK_NEAR(db.row_h, 1080);
    CHECK_NEAR(db.site_w, 216);
    CHECK(db.rows[4].segs.size() == 2);  // the tap sits in row 4 (y 4320)
    CHECK_NEAR(db.rows[4].segs[0].xl, 432);
    CHECK_NEAR(db.rows[4].segs[0].xh, 5400);
    CHECK_NEAR(db.rows[4].segs[1].xl, 5616);
    CHECK(db.rows[0].segs.size() == 1);
    // place u0 at (1080, 0) N: A pin at (1180, 500); FS flips y: 1080 - 500 = 580
    Cell& c = db.cells[0];
    c.x = 1080;
    c.y = 0;
    const Pin& a = db.pins[size_t(db.nets[0].pins[1])];
    CHECK_NEAR(db.pin_x(a), 1180);
    CHECK_NEAR(db.pin_y(a), 500);
    c.y = 1080;
    c.flip = true;
    CHECK_NEAR(db.pin_y(a), 1080 + 580);
    CHECK_NEAR(db.net_hpwl(0), 1180 + (5400 - 1660));
  });

  run("def: special wires; pre-routes as placement obstructions", [&] {
    Def d = read_def(make_def(4), "t.def");
    CHECK(d.special_wires.size() == 2);  // the via-only M2 entry has no segment
    const SpecialWire& m3 = d.special_wires[1];
    CHECK(m3.layer == "M3" && m3.net == "VDD");
    CHECK_NEAR(m3.r.xl, 2019);
    CHECK_NEAR(m3.r.xh, 2069);
    CHECK_NEAR(d.special_wires[0].r.xh, 10800 + 144);  // '*' repeats the previous y
    BuildOptions o;
    o.preroute_obs_layers = {"M3"};
    Db db = build_db(lef, d, o);
    CHECK(db.rows[0].segs.size() == 2);
    CHECK_NEAR(db.rows[0].segs[0].xh, 1944);  // snapped inward to the site grid
    CHECK_NEAR(db.rows[0].segs[1].xl, 2160);
    Db plain = build_db(lef, d);
    CHECK(plain.rows[0].segs.size() == 1);
  });

  run("pin obstructions: an M2 pin needs two wire widths outside an M3 stripe", [&] {
    // the same INV, with pin A as a 30 x 10 DBU M2 shape at x 50..80
    std::string text = kLef;
    text.replace(text.find("LAYER M1 ;\n        RECT 0.05 0.2 0.15 0.8 ;"),
                 std::string("LAYER M1 ;\n        RECT 0.05 0.2 0.15 0.8 ;").size(), "LAYER M2 ;\n        RECT 0.05 0.5 0.08 0.51 ;");
    Lef l2;
    l2.read_text(text, "m2.lef");
    Def d = read_def(make_def(4), "t.def");
    BuildOptions o;
    o.pin_obs_layers = {"M3"};  // stripe x 2019..2069
    Db db = build_db(l2, d, o);
    CHECK(!db.pins_clear(0, 1980, 0, false));  // A at 2030..2060: fully under it
    CHECK(!db.pins_clear(0, 1955, 0, false));  // A at 2005..2035: 14 left uncovered < 20
    CHECK(db.pins_clear(0, 1945, 0, false));   // A at 1995..2025: 24 uncovered
    CHECK(db.pins_clear(0, 1000, 0, false));   // nowhere near
    // a pin left out of placement (scan input) is still checked
    o.ignore_pins = {{"u0", "A"}};
    Db ig = build_db(l2, d, o);
    CHECK(ig.cell_unrouted[0].size() == 1);
    CHECK(!ig.pins_clear(0, 1980, 0, false));
    CHECK(ig.pins_clear(0, 1945, 0, false));
  });

  run("pin obstructions: pins_clear, repair after legalization, checker", [&] {
    Def d = read_def(make_def(120), "t.def");
    BuildOptions o;
    o.pin_obs_layers = {"M3"};  // the M3 stripe covers x 2019..2069
    Db db = build_db(lef, d, o);
    CHECK(db.pin_obs.size() == 1 && db.rows[0].segs.size() == 1);  // the cell may still overlap it
    // INV pins: A at x 50..150, Y at 250..350 from the cell origin; a pin is
    // blocked when one of its shapes spans the whole stripe
    CHECK(!db.pins_clear(0, 1944, 0, false));  // A at 1994..2094 spans 2019..2069
    CHECK(!db.pins_clear(0, 1728, 0, false));  // Y at 1978..2078 spans it
    CHECK(db.pins_clear(0, 1512, 0, false));   // both pins left of it
    CHECK(db.pins_clear(0, 1900, 0, false));   // A at 1950..2050 only partly under it
    CHECK(db.pins_clear(0, 2160, 0, false));   // both right of it
    std::mt19937 rng(3);
    std::normal_distribution<double> nx(2160, 400), ny(5400, 600);
    for (int c : db.movable) {
      db.cells[size_t(c)].x = nx(rng);
      db.cells[size_t(c)].y = ny(rng);
    }
    legalize(db);
    int failed = -1;
    int moved = repair_pin_access(db, &failed);
    CHECK(moved > 0 && failed == 0);
    CHECK(check_legal(db).empty());
    DpOptions dp;
    dp.verbose = false;
    detailed_place(db, dp);
    CHECK(check_legal(db).empty());
    Db one = build_db(lef, read_def(make_def(1), "one.def"), o);
    one.cells[0].x = 1944;  // a pin under the stripe, otherwise legal
    one.cells[0].y = 0;
    CHECK(check_legal(one).find("pin obstruction") != std::string::npos);
    one.cells[0].x = 1512;
    CHECK(check_legal(one).empty());
  });

  run("legalize: cells piled on one spot become legal with small displacement", [&] {
    Def d = read_def(make_def(120), "t.def");
    Db db = build_db(lef, d);
    std::mt19937 rng(7);
    std::normal_distribution<double> nx(5400, 300), ny(5400, 300);
    for (int c : db.movable) {
      db.cells[size_t(c)].x = nx(rng);
      db.cells[size_t(c)].y = ny(rng);
    }
    LegalResult r = legalize(db);
    CHECK(r.failed == 0);
    CHECK(check_legal(db).empty());
    // 120 x 432 DBU = 51,840 DBU of cells around one point fill about 5 rows of
    // 10,368 DBU: about 2,600 DBU mean |dx| plus about 1,000 DBU mean |dy| at best.
    CHECK(r.avg_disp < 4000);
  });

  run("check_legal: catches overlap, off-grid, wrong orientation, fixed overlap", [&] {
    Def d = read_def(make_def(2), "t.def");
    Db db = build_db(lef, d);
    auto set = [&](int c, double x, double y, bool f) {
      db.cells[size_t(c)].x = x;
      db.cells[size_t(c)].y = y;
      db.cells[size_t(c)].flip = f;
    };
    set(0, 864, 0, false);
    set(1, 1296, 0, false);
    CHECK(check_legal(db).empty());
    set(1, 1080, 0, false);
    CHECK(check_legal(db).find("overlaps") != std::string::npos);
    set(1, 1300, 0, false);
    CHECK(check_legal(db).find("site grid") != std::string::npos);
    set(1, 1296, 1080, false);
    CHECK(check_legal(db).find("orientation") != std::string::npos);
    set(1, 5400, 4320, false);  // on the tap
    CHECK(!check_legal(db).empty());
    set(1, 216, 0, false);  // on the blockage
    CHECK(!check_legal(db).empty());
  });

  run("net MST length and RUDY congestion map", [&] {
    Def d = read_def(make_def(40), "t.def");
    Db db = build_db(lef, d);
    GpOptions g;
    g.verbose = false;
    g.target_density = 0.9;
    g.bins = 16;
    global_place(db, g);
    legalize(db);
    double mst_sum = 0, hp_sum = 0;
    for (size_t n = 0; n < db.nets.size(); ++n) {
      double m = db.net_mst(int(n)), h = db.net_hpwl(int(n));
      if (db.nets[n].pins.size() == 2) CHECK_NEAR(m, h);  // two pins: MST = HPWL
      CHECK(m >= h - 1e-6);                                 // a spanning tree is never shorter than HPWL
      mst_sum += m;
      hp_sum += h;
    }
    CHECK(mst_sum > 0 && hp_sum > 0);
    // RUDY conserves wire: sum of demand x bin area = sum of each net's
    // max(HPWL, one row), less the part of boxes that stick out of the core
    // (the I/O pins sit on the die edge here, so a little is lost).
    const double u = double(db.dbu), bin = 4 * db.row_h / u;
    CongestionMap m = rudy(db, bin, 1e9);
    double mass = 0;
    for (double v : m.demand) mass += v * bin * bin;
    double want = 0;
    for (size_t n = 0; n < db.nets.size(); ++n)
      if (db.nets[n].pins.size() >= 2) want += std::max(db.net_hpwl(int(n)) / u, db.row_h / u);
    CHECK(mass <= want + 1e-9);
    CHECK(mass > 0.98 * want);
    CHECK(m.peak >= m.p99 && m.p99 >= 0 && m.mean > 0);
    CHECK(m.over == 0);  // supply far above demand
    CongestionMap tight = rudy(db, bin, 1e-9);
    CHECK(tight.over > 0);
  });

  run("flow: global + legalize + detailed on a chain; DEF round trip", [&] {
    Def d = read_def(make_def(40), "t.def");
    Db db = build_db(lef, d);
    GpOptions g;
    g.verbose = false;
    g.target_density = 0.9;
    g.bins = 16;
    global_place(db, g);
    CHECK(density_overflow(db, 0.9, 16) < 0.2);
    legalize(db);
    double before = db.hpwl();
    DpOptions o;
    o.verbose = false;
    DpResult r = detailed_place(db, o);
    CHECK(r.hpwl_after <= before + 1e-6);
    CHECK(check_legal(db).empty());
    // A straight chain from x=0 to x=10800 at y=5400: HPWL is at least 10800.
    double hp = db.hpwl();
    CHECK(hp >= 10800);
    CHECK(hp < 2.0 * 10800);
    std::string out = write_def(d, placed_comps(db, d));
    Def back = read_def(out, "back.def");
    Db db2 = build_db(lef, back);
    CHECK_NEAR(db2.hpwl(), hp);
    CHECK(back.comps[0].status == "PLACED");
    CHECK(back.comps[40].status == "FIXED" && back.comps[40].name == "tap\\[0\\]");
    CHECK(out.find("SPECIALNETS") != std::string::npos);
  });

  run("overflow: a pile overflows, a spread placement does not", [&] {
    Def d = read_def(make_def(100), "t.def");
    Db db = build_db(lef, d);
    for (int c : db.movable) {
      db.cells[size_t(c)].x = 5000;
      db.cells[size_t(c)].y = 5000;
    }
    double piled = density_overflow(db, 1.0, 16);
    legalize(db);
    double spread = density_overflow(db, 1.0, 16);
    CHECK(piled > 0.9);
    CHECK(spread < 0.05);
  });


  // The test netlist is a chain in -> u0 -> ... -> out; read it as one scan
  // chain with A as scan input and Y as scan output.
  auto chain_scandef = [](int n, const std::vector<int>& file_order, int chains = 1) {
    std::ostringstream o;
    o << "VERSION 5.5 ;\nDESIGN chain ;\nSCANCHAINS " << chains << " ;\n";
    size_t per = file_order.size() / size_t(chains);
    for (int c = 0; c < chains; ++c) {
      o << "- c" << c << "\n  + START PIN in\n  + FLOATING\n";
      for (size_t j = per * size_t(c); j < per * size_t(c + 1); ++j)
        o << "    u" << file_order[j] << " ( IN A ) ( OUT Y )\n";
      o << "  + PARTITION p0 MAXBITS " << n << "\n  + STOP PIN out ;\n";
    }
    o << "END SCANCHAINS\nEND DESIGN\n";
    return o.str();
  };
  auto scatter = [](Db& db, unsigned seed) {
    std::mt19937 rng(seed);
    for (int c : db.movable) {
      db.cells[size_t(c)].x = double(432 + 216 * int(rng() % 45));
      db.cells[size_t(c)].y = double(1080 * int(rng() % 10));
    }
  };

  run("scandef: read, write, read back", [&] {
    std::vector<int> ord = {3, 1, 0, 2};
    ScanDef s = read_scandef(chain_scandef(4, ord) + "# comment\n", "t.scandef");
    CHECK(s.design == "chain" && s.chains.size() == 1);
    const ScanChain& c = s.chains[0];
    CHECK(c.start_comp == "PIN" && c.start_pin == "in" && c.stop_comp == "PIN" && c.stop_pin == "out");
    CHECK(c.floating.size() == 4 && c.floating[0].comp == "u3" && c.floating[0].in_pin == "A" &&
          c.floating[0].out_pin == "Y");
    CHECK(c.partition == "p0" && c.maxbits == 4);
    ScanDef b = read_scandef(write_scandef(s));
    CHECK(b.chains.size() == 1 && b.chains[0].floating.size() == 4 && b.chains[0].floating[3].comp == "u2");
    ScanDef cp = read_scandef(
        "SCANCHAINS 1 ;\n- x + START PIN in + COMMONSCANPINS ( IN A ) ( OUT Y ) + ORDERED u0 u1 + STOP PIN out ;\n"
        "END SCANCHAINS\n");
    CHECK(cp.chains[0].ordered.size() == 1 && cp.chains[0].ordered[0][1].comp == "u1" &&
          cp.chains[0].ordered[0][1].in_pin == "A");
  });

  run("scan: the netlist order is traced, not the file order", [&] {
    Def d = read_def(make_def(6), "t.def");
    Db db = build_db(lef, d);
    Scan sc = build_scan(lef, d, db, read_scandef(chain_scandef(6, {4, 2, 0, 5, 1, 3})));
    CHECK(sc.order.size() == 1 && sc.order[0].blocks.size() == 6);
    bool in_order = true;
    for (size_t j = 0; j < 6; ++j)
      in_order = in_order && sc.flops[size_t(sc.order[0].blocks[j][0])].names.comp == "u" + std::to_string(j);
    CHECK(in_order);
    // all cells at one point: only the two port hops remain
    for (int c : db.movable) db.cells[size_t(c)].x = 5400, db.cells[size_t(c)].y = 5400;
    double len = sc.total_length(db);
    CHECK(len > 10800 && len < 14000);  // in (0,5400) -> cells -> out (10800,5400), plus pin offsets
  });

  run("scan: ignore drops scan inputs and scan-enable nets from placement", [&] {
    Def d = read_def(make_def(6), "t.def");
    ScanIgnore ig = scan_ignore(d, read_scandef(chain_scandef(6, {0, 1, 2, 3, 4, 5})), "in");
    CHECK(ig.pins.size() == 6 && ig.nets.size() == 1 && ig.nets[0] == "n0");
    BuildOptions o;
    o.ignore_pins = ig.pins;
    o.ignore_nets = ig.nets;
    Db db = build_db(lef, d, o);
    CHECK(db.nets.size() == 1 && db.nets[0].name == "n6");  // only the hop into the scan-out port is left
    CHECK(db.movable.size() == 6);
  });

  run("scan reorder within a chain: shorter, same flops, last flop kept", [&] {
    const int n = 40;
    Def d = read_def(make_def(n), "t.def");
    Db db = build_db(lef, d);
    scatter(db, 7);
    std::vector<int> ord(n);
    std::iota(ord.begin(), ord.end(), 0);
    Scan sc = build_scan(lef, d, db, read_scandef(chain_scandef(n, ord)));
    double before = sc.total_length(db);
    ReorderOptions ro;
    ro.across_chains = false;
    ReorderResult r = reorder_scan(db, sc, ro);
    CHECK_NEAR(r.before, before);
    CHECK(r.after < 0.5 * r.before);
    CHECK_NEAR(r.after, sc.total_length(db));
    std::set<int> seen;
    for (const auto& b : sc.order[0].blocks) seen.insert(b[0]);
    CHECK(seen.size() == size_t(n) && sc.order[0].blocks.size() == size_t(n));
    CHECK(sc.flops[size_t(sc.order[0].blocks.back()[0])].names.comp == "u39");
    // apply the ECO to the netlist and trace the chain: in -> every flop once -> out
    std::string eco = innovus_eco(d, sc);
    std::map<std::string, std::string> a_net;  // flop -> net on its A (scan input)
    for (int i = 0; i < n; ++i) a_net["u" + std::to_string(i)] = "n" + std::to_string(i);
    std::istringstream es(eco);
    std::string line;
    int disc = 0, conn = 0;
    while (std::getline(es, line)) {
      if (line.rfind("disconnect_pin", 0) == 0) ++disc;
      if (line.rfind("connect_pin", 0) != 0) continue;
      ++conn;
      auto inst = line.substr(line.find('{') + 1, line.find('}') - line.find('{') - 1);
      auto net = line.substr(line.rfind('{') + 1, line.rfind('}') - line.rfind('{') - 1);
      CHECK(line.find("-pin A ") != std::string::npos);
      a_net[inst] = net;
    }
    CHECK(disc == conn && conn > 0);
    std::string cur = "n0";  // driven by PIN in; net n<i+1> is driven by u<i>/Y
    std::vector<std::string> walk;
    for (int step = 0; step < n; ++step) {
      std::string next;
      for (auto& [f, net] : a_net)
        if (net == cur) next = f;
      if (next.empty()) break;
      walk.push_back(next);
      cur = "n" + std::to_string(std::stoi(next.substr(1)) + 1);
    }
    CHECK(walk.size() == size_t(n) && std::set<std::string>(walk.begin(), walk.end()).size() == size_t(n));
    CHECK(cur == "n" + std::to_string(n));  // the last flop drives the scan-out net
    for (size_t j = 0; j < walk.size(); ++j)
      CHECK(walk[j] == sc.flops[size_t(sc.order[0].blocks[j][0])].names.comp);
    // the scan DEF for the new order lists every flop once
    ScanDef back = read_scandef(scandef_for_order(sc));
    CHECK(back.chains[0].floating.size() == size_t(n) && back.chains[0].floating.back().comp == "u39");
  });

  run("scan reorder across chains: chain sizes and last flops kept", [&] {
    const int n = 40;
    Def d = read_def(make_def(n), "t.def");
    Db db = build_db(lef, d);
    scatter(db, 11);
    std::vector<int> ord(n);
    std::iota(ord.begin(), ord.end(), 0);
    std::shuffle(ord.begin(), ord.end(), std::mt19937(3));
    Scan sc = build_scan(lef, d, db, read_scandef(chain_scandef(n, ord, 4)));  // file order (no stitched nets)
    std::vector<std::string> lasts;
    for (const auto& o : sc.order) lasts.push_back(sc.flops[size_t(o.blocks.back()[0])].names.comp);
    ReorderResult r = reorder_scan(db, sc);
    CHECK(r.after < r.before);
    std::set<int> seen;
    bool sizes = true, kept = true;
    for (size_t k = 0; k < sc.order.size(); ++k) {
      sizes = sizes && sc.order[k].blocks.size() == 10;
      kept = kept && sc.flops[size_t(sc.order[k].blocks.back()[0])].names.comp == lasts[k];
      for (const auto& b : sc.order[k].blocks) seen.insert(b[0]);
    }
    CHECK(sizes && kept && seen.size() == size_t(n));
    CHECK(r.moved_between_chains > 0);
  });

  std::printf("\n%d checks, %d failed\n", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
