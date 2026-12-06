// Unit tests on a small hand-written LEF/DEF: readers, writer, legalizer,
// detailed placement and the full flow on a chain of cells.
#include <cmath>
#include <cstdio>
#include <functional>
#include <random>
#include <sstream>
#include <string>

#include "congestion.h"
#include "db.h"
#include "gp.h"
#include "legal.h"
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

int main() {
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

  std::printf("\n%d checks, %d failed\n", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
