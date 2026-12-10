// LEF and DEF readers: the subset a standard-cell placer needs.
//
// LEF: macro size, class and the center of each signal pin's first port shape.
// DEF: units, die area, rows, I/O pins, components, nets and placement
// blockages. The DEF text is kept so a placed copy can be written by replacing
// only the COMPONENTS section.
#pragma once
#include <string>
#include <unordered_map>
#include <vector>

namespace pl {

struct Rect {
  double xl = 0, yl = 0, xh = 0, yh = 0;
  double w() const { return xh - xl; }
  double h() const { return yh - yl; }
};

struct MacroPin {
  std::string name;
  double x = 0, y = 0;  // pin center relative to the macro origin, microns, orientation N
  Rect box;             // bounding box of the first port's shapes, same frame
  std::vector<std::pair<double, double>> xspans;  // x extent of each shape of the first port
  struct Shape {
    std::string layer;
    Rect r;
  };
  std::vector<Shape> shapes;  // every shape of the first port, with its layer
};

struct Macro {
  std::string name, cls;  // cls: CORE, CORE WELLTAP, BLOCK, ...
  double w = 0, h = 0;    // microns
  std::vector<MacroPin> pins;
  int pin_index(const std::string& n) const;
};

struct Lef {
  std::unordered_map<std::string, Macro> macros;
  void read_text(const std::string& text, const std::string& file = "<lef>");
};

struct DefRow {
  std::string name, site, orient;
  long x = 0, y = 0, nx = 0, ny = 0, sx = 0, sy = 0;
};

struct DefPin {
  std::string name, net, dir;
  bool placed = false;
  long x = 0, y = 0;  // placement point
};

struct DefComp {
  std::string name, macro;
  std::string status;  // "" (unplaced), PLACED, FIXED, COVER
  long x = 0, y = 0;
  std::string orient = "N";
};

struct DefConn {
  std::string comp;  // "PIN" for an I/O pin
  std::string pin;
};

struct DefNet {
  std::string name, use;
  std::vector<DefConn> conns;
};

// One special-net (power) wire segment: a path of the given width between two points.
struct SpecialWire {
  std::string net, layer;
  Rect r;  // DBU, path widened by half its width on both sides
};

struct Def {
  std::string design;
  long dbu = 1000;  // database units per micron
  Rect die;         // DBU
  std::vector<DefRow> rows;
  std::vector<DefPin> pins;
  std::vector<DefComp> comps;
  std::vector<DefNet> nets;
  std::vector<Rect> place_blockages;  // hard placement blockages, DBU
  std::vector<SpecialWire> special_wires;
  std::string text;                   // the file as read
  size_t comp_begin = 0, comp_end = 0;  // [begin, end) of "COMPONENTS ... END COMPONENTS"
};

Def read_def(const std::string& text, const std::string& file = "<def>");

// Writes the DEF text with the COMPONENTS section regenerated from comps.
std::string write_def(const Def& d, const std::vector<DefComp>& comps);

// DEF escapes bus brackets and hierarchy characters with '\'; this removes the
// escapes so names match the Verilog netlist ("r_reg\[3\]" -> "r_reg[3]").
std::string def_unescape(const std::string& s);

}  // namespace pl
