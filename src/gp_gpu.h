// Nesterov global placement on an NVIDIA GPU (CUDA + cuBLAS), DREAMPlace-style.
//
// The same algorithm as the CPU loop in gp.cpp (WA wirelength, electrostatic
// density with the Poisson equation solved by the DCT as dense matrix products,
// Nesterov with Lipschitz step estimate and backtracking, diagonal
// preconditioner, lambda/gamma schedules). global_place() builds the start
// point, fillers and density grid on the CPU, then hands this loop the arrays.
// Only scalars (step length, HPWL, overflow) return to the host each iteration.
//
// Kernels: one warp per net for the wirelength gradient and HPWL, one thread
// per object for the density deposit and gather (atomic adds), cuBLAS GEMMs for
// the DCT, block reductions for the step estimate and overflow. Positions and
// gradients are float (default) or double (fp64); sums are always double.
#pragma once
#include <functional>
#include <string>
#include <vector>

namespace pl {

struct NesterovInput {
  size_t nm = 0, N = 0;  // movable cells first, then fillers
  std::vector<double> w, h, sw, sh, scale, area, npins;  // per object
  std::vector<double> ux, uy;                             // start (centers)
  // pins: movable index (-1 = fixed), offset from the cell center, fixed position
  std::vector<int> pvar;
  std::vector<double> poffx, poffy, fixx, fixy;
  std::vector<int> net_start, net_pins;  // CSR, net_start.size() = nets + 1
  std::vector<double> net_w;
  int M = 0;  // bins per side
  double gxl = 0, gyl = 0, bw = 0, bh = 0, W = 0, H = 0;
  std::vector<double> fixed;  // fixed area per bin (scaled, clamped)
  double cxl = 0, cxh = 0, cyl = 0, cyh = 0;  // core
  double target = 1, mov_area = 0;
  double init_lambda_ratio = 8e-5, stop_overflow = 0.1;
  int max_iters = 3000;
  bool verbose = true, fp64 = false;
  double dbu = 1000;
  std::vector<double> checkpoints;  // descending overflows
  // Called at each checkpoint with the movable centers; may change net_w (same size).
  std::function<void(const std::vector<double>& X, const std::vector<double>& Y, double tau,
                     std::vector<double>& net_w)>
      on_checkpoint;
};

struct NesterovOutput {
  std::vector<double> ux, uy;  // movable centers
  int iters = 0;
  double overflow = 0;
  double seconds = 0;  // Nesterov loop, device time included (synchronized)
  // Per-phase totals in seconds (synchronized timers; only with profile)
  double t_wl = 0, t_density = 0, t_dct = 0, t_other = 0;
  std::string device;
};

// True if this build has CUDA support and a device is present.
bool gpu_available(std::string* why = nullptr);
void nesterov_gpu(const NesterovInput& in, NesterovOutput& out, bool profile);

}  // namespace pl
