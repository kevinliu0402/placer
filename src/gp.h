// Global placement: analytical, in the style of ePlace / RePlAce.
//
//   minimize  W(x, y) + lambda * N(x, y)
//
// W is the weighted-average (WA) wirelength model, N the electrostatic
// potential energy of the cell density (Poisson equation solved with a 2-D
// DCT on a bin grid). Filler cells take up the whitespace above the target
// density. Nesterov's method with a Lipschitz step estimate and a diagonal
// preconditioner; lambda grows until the density overflow is below the stop
// value. The start point is a quadratic placement with the bound-to-bound
// (B2B) net model solved by conjugate gradients.
#pragma once
#include <functional>
#include <string>
#include <vector>

#include "db.h"

namespace pl {

struct GpOptions {
  double target_density = 1.0;  // per-bin density the spreading aims for
  int bins = 0;                 // bins per side, power of 2; 0 = from the object count
  int max_iters = 3000;
  double stop_overflow = 0.10;
  int b2b_iters = 8;            // quadratic placement passes before Nesterov
  int b2b_max_degree = 200;     // larger nets are left out of the quadratic placement
  double init_lambda_ratio = 8e-5;
  unsigned seed = 1;
  bool verbose = true;
  bool gpu = false;       // run the Nesterov loop on the GPU (CUDA build, make GPU=1)
  bool gpu_fp64 = false;  // GPU in double precision instead of float
  bool profile = false;   // time wirelength / density / DCT phases (synchronizes the GPU)
  // Called when the overflow first drops below each value (descending); the
  // callback may change net weights. Cell positions in the Db are current.
  std::vector<double> checkpoints;
  std::function<void(Db&, double overflow)> on_checkpoint;
  // Routability (RePlAce-style cell inflation): when the overflow first drops
  // below each value in inflate_at, `inflate` gets the current placement and
  // returns an area factor (>= 1) per cell (indexed like Db::cells). Cells
  // grow by it (both sides by its square root), up to inflate_max in total;
  // the inflated cells of each density field fill at most inflate_budget of
  // its target capacity (target density x free area), and the field's
  // fillers shrink to keep the total at the target. After each round the
  // optimizer restarts (momentum and step length). CPU only.
  std::vector<double> inflate_at;
  std::function<void(const Db&, std::vector<double>& factor)> inflate;
  double inflate_max = 2.5;
  double inflate_budget = 0.9;
};

struct GpResult {
  int iters = 0;
  double overflow = 0;
  double hpwl = 0;
  double seconds = 0;
  double nesterov_seconds = 0;           // the Nesterov loop alone (after B2B, fillers, grid)
  double t_wl = 0, t_density = 0, t_dct = 0;  // with profile
  std::string device;                    // "cpu" or the GPU name
};

GpResult global_place(Db& db, const GpOptions& opt);

// Overflow of the current Db positions on a grid of the given size:
// sum over bins of the area above target, over the movable area.
double density_overflow(const Db& db, double target_density, int bins);

}  // namespace pl
