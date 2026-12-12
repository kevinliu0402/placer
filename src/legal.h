// Legalization and detailed placement.
//
// legalize(): Abacus (Spindler et al., ISPD 2008). Cells are taken in x
// order; each goes to the row segment where, after merging overlapping
// clusters, it moves the least. Positions snap to the site grid and cells take
// the row orientation.
//
// detailed_place(): moves that keep the placement legal and accept only
// HPWL gains: (1) move a cell into a gap at the center of its optimal region
// (the median box of its nets without it), or swap it with a same-width cell
// there; (2) reorder each window of 3 neighbors in a row segment.
#pragma once
#include <string>

#include "db.h"

namespace pl {

struct LegalResult {
  int failed = 0;            // cells that found no space
  double avg_disp = 0;       // mean |dx| + |dy| from the global placement, DBU
  double max_disp = 0;
  double seconds = 0;
};

LegalResult legalize(Db& db);

// After legalize(): moves each cell with a signal pin under a pin obstruction
// to the nearest free position where its pins are clear. Returns the number of
// cells moved; *failed gets the number that found no position. With
// local_first, each such cell is first fixed by re-placing it and its row
// neighbors in their order (minimum displacement, dynamic programming over
// sites), and moved to a gap elsewhere only if its row has no solution; this
// keeps cells near their legalized positions in dense designs.
int repair_pin_access(Db& db, int* failed = nullptr, bool local_first = false);

struct DpOptions {
  int passes = 8;
  double min_gain = 0.0005;  // stop when a pass gains less than this fraction of HPWL
  int search_rows = 2;       // rows above and below the optimal row tried by a move
  bool verbose = true;
};

struct DpResult {
  double hpwl_before = 0, hpwl_after = 0;
  int moves = 0, swaps = 0, reorders = 0;
  double seconds = 0;
};

DpResult detailed_place(Db& db, const DpOptions& opt = {});

// Checks rows, site alignment, segments (no fixed-object overlap) and that no
// two movable cells overlap. Returns "" when legal, else the first problem.
std::string check_legal(const Db& db);

}  // namespace pl
