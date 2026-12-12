// Placement database built from LEF + DEF. All coordinates in DEF database
// units (DBU). A cell's (x, y) is its lower-left corner.
#pragma once
#include <string>
#include <vector>

#include "lefdef.h"

namespace pl {

struct Cell {
  std::string name;   // as in the DEF (escaped)
  int comp = -1;      // index into Def::comps, -1 for I/O pins and blockages
  double w = 0, h = 0;
  double x = 0, y = 0;
  bool fixed = false;
  bool flip = false;  // FS orientation (mirrored about the x axis)
  int region = -1;    // fence region the cell must be placed in, -1 for none
  int edge_l = 0, edge_r = 0;  // LEF58 edge types of the left and right edges
};

// A fence region: its cells must be placed inside the union of the
// rectangles, and no other movable cell may be placed there.
struct Region {
  std::string name;
  std::vector<Rect> rects;  // DBU
  bool contains(double x0, double y0, double x1, double y1) const;  // box inside one rectangle
};

struct Pin {
  std::string name;  // LEF pin name ("" for an I/O pin)
  int cell = -1;
  int net = -1;
  double dx = 0, dy = 0;  // offset from the lower-left corner in orientation N
  std::vector<std::pair<double, double>> xspans;  // x extent of each pin shape, from the lower-left corner
  struct Shape {
    int layer = 0;  // metal number (M2 -> 2), 0 for other layers
    double xl = 0, xh = 0, h = 0;  // x extent from the lower-left corner, and height (wire width)
  };
  std::vector<Shape> shapes;
};

struct Net {
  std::string name;
  std::vector<int> pins;
  double weight = 1;
};

// One placement row: a run of sites at height y. Rows are cut into segments
// where fixed cells or blockages cover them.
struct Segment {
  double xl = 0, xh = 0;
  int region = -1;  // fence region the segment lies in, -1 for the default area
};
struct Row {
  double y = 0, h = 0;
  double x0 = 0, site_w = 0;  // site origin and pitch
  bool flip = false;
  std::vector<Segment> segs;
};

struct Db {
  long dbu = 1000;
  Rect die, core;  // core = bounding box of the rows
  std::vector<Cell> cells;
  std::vector<Pin> pins;
  std::vector<Net> nets;
  std::vector<Row> rows;
  std::vector<std::vector<int>> cell_pins;
  // Pins left out of the nets (BuildOptions::ignore_pins), kept so that pin
  // access is still checked for them. Not in any net and not in cell_pins.
  std::vector<Pin> unrouted_pins;
  std::vector<std::vector<int>> cell_unrouted;
  std::vector<int> movable;  // indices of movable cells
  // Shapes no signal pin may overlap (e.g. power stripes above the pin layer
  // that would block pin access). Cells may sit under them otherwise.
  std::vector<Rect> pin_obs;
  std::vector<int> pin_obs_layer;  // metal number of each pin_obs shape
  double row_h = 0, site_w = 0;
  // Routing layers from the technology LEF (pitch in DBU) and the routing
  // obstructions on them: special-net wires, DEF layer blockages and the
  // OBS shapes of fixed macros. Used for the routing supply estimate.
  struct RouteLayer {
    int metal = 0;
    bool horizontal = false;
    double pitch = 0;
  };
  std::vector<RouteLayer> route_layers;
  std::vector<std::pair<int, Rect>> route_obs;  // (metal, shape)
  std::vector<Region> regions;
  std::vector<EdgeSpacing> edge_spacing;  // DBU
  double edge_space(int a, int b) const;
  // Required gap between cell a on the left and cell b on its right (DBU).
  double edge_gap(int a, int b) const {
    return edge_spacing.empty() ? 0 : edge_space(cells[size_t(a)].edge_r, cells[size_t(b)].edge_l);
  }

  double pin_x(const Pin& p) const { return cells[size_t(p.cell)].x + p.dx; }
  double pin_y(const Pin& p) const {
    const Cell& c = cells[size_t(p.cell)];
    return c.y + (c.flip ? c.h - p.dy : p.dy);
  }
  // True if no signal pin of cell c is blocked by a pin obstruction when the
  // cell is at (x, y) with orientation flip. A pin is blocked when one of its
  // shapes spans the full width of an obstruction it overlaps. (This matches
  // every pin-access violation Innovus check_place reported for M3 power
  // stripes over ASAP7 cells; smaller overlaps leave access points free.)
  // A pin shape on the metal layer just below the obstruction (M2 under M3)
  // is also blocked when less than two wire widths of it are left uncovered:
  // there is no room for a via up. (Fitted to every pin-access violation
  // Innovus reported for ASAP7 scan flops, whose D/SI/SE pins are on M2.)
  bool pins_clear(int c, double x, double y, bool flip) const;
  // pin_obs by y band (built on first use; rebuilt if pin_obs grows)
  mutable std::vector<std::vector<int>> obs_band;
  mutable double obs_band_h = 0, obs_band_y0 = 0;
  mutable size_t obs_band_n = 0;
  double net_hpwl(int n) const;
  // Rectilinear minimum spanning tree length of a net's pins (Prim, O(p^2)), DBU.
  // Tracks the routed length of clustered many-pin nets better than HPWL.
  double net_mst(int n) const;
  double hpwl() const;           // sum over nets, DBU
  double weighted_hpwl() const;  // with Net::weight
};

struct BuildOptions {
  int skip_net_degree = 0;  // nets with more pins are left out of placement (0 = keep all)
  // Special-net (power) wires on these layers become placement obstructions,
  // like Innovus' place_detail_preroute_as_obs: e.g. vertical M3 stripes that
  // would block access to M1 cell pins underneath.
  std::vector<std::string> preroute_obs_layers;
  // Special-net wires on these layers must not cover a signal pin (the cell
  // itself may overlap them): the precise form of the rule above.
  std::vector<std::string> pin_obs_layers;
  double pin_obs_margin = 0;  // um added around each pin obstruction (wire spacing + half a via pad)
  // Left out of placement (like Innovus place_global_ignore_scan): these
  // (component, pin) connections and these nets.
  std::vector<std::pair<std::string, std::string>> ignore_pins;
  std::vector<std::string> ignore_nets;
};

// Metal number of a layer name ("M2", "metal2" -> 2), 0 if it is not a metal layer.
int metal(const std::string& layer);

// Edge padding for legalization: widens each cell by enough whitespace on
// its typed edges that any two abutting padded cells meet the edge spacing
// table. pad_l/pad_r per cell, DBU, multiples of the site width.
void edge_pads(const Db& db, std::vector<double>& pad_l, std::vector<double>& pad_r);

// Movable: every unplaced or PLACED component. FIXED components, I/O pins and
// placement blockages are fixed. Rows get their segments from the fixed objects.
Db build_db(const Lef& lef, const Def& def, BuildOptions opt = {});

// Copies cell positions back to DEF components (status PLACED, orientation from flip).
std::vector<DefComp> placed_comps(const Db& db, const Def& def);

}  // namespace pl
