#include "gp.h"

#include "gp_gpu.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <stdexcept>

namespace pl {

namespace {

constexpr double kPi = 3.14159265358979323846;

// ------------------------------------------------------------ dense helpers

// out = A * B, all M x M row-major
void matmul(const std::vector<double>& A, const std::vector<double>& B, std::vector<double>& out, int M) {
  std::fill(out.begin(), out.end(), 0.0);
  for (int i = 0; i < M; ++i) {
    double* o = &out[size_t(i) * size_t(M)];
    for (int k = 0; k < M; ++k) {
      double a = A[size_t(i) * size_t(M) + size_t(k)];
      if (a == 0) continue;
      const double* b = &B[size_t(k) * size_t(M)];
      for (int j = 0; j < M; ++j) o[j] += a * b[j];
    }
  }
}

// ------------------------------------------------------------ density grid

struct Grid {
  int M = 0;
  double xl = 0, yl = 0, bw = 0, bh = 0, W = 0, H = 0;
  std::vector<double> C, CT, S, ST;  // C[u][b] = cos(pi u (2b+1) / 2M)
  std::vector<double> wu, wv;
  std::vector<double> fixed;         // fixed area per bin (scaled by target density)
  std::vector<double> mov, rho, a, t1, t2, ex, ey;

  void init(const Rect& core, int m) {
    M = m;
    xl = core.xl;
    yl = core.yl;
    W = core.w();
    H = core.h();
    bw = W / M;
    bh = H / M;
    size_t n = size_t(M) * size_t(M);
    C.assign(n, 0);
    CT.assign(n, 0);
    S.assign(n, 0);
    ST.assign(n, 0);
    for (int u = 0; u < M; ++u)
      for (int b = 0; b < M; ++b) {
        double ang = kPi * u * (2 * b + 1) / (2.0 * M);
        C[size_t(u) * size_t(M) + size_t(b)] = std::cos(ang);
        S[size_t(u) * size_t(M) + size_t(b)] = std::sin(ang);
        CT[size_t(b) * size_t(M) + size_t(u)] = std::cos(ang);
        ST[size_t(b) * size_t(M) + size_t(u)] = std::sin(ang);
      }
    wu.resize(size_t(M));
    wv.resize(size_t(M));
    for (int u = 0; u < M; ++u) {
      wu[size_t(u)] = kPi * u / W;
      wv[size_t(u)] = kPi * u / H;
    }
    fixed.assign(n, 0);
    for (auto* v : {&mov, &rho, &a, &t1, &t2, &ex, &ey}) v->assign(n, 0);
  }

  // Calls f(bin index, overlap area) for every bin a rectangle overlaps.
  template <class F>
  void for_overlap(double x0, double y0, double x1, double y1, F&& f) const {
    int bx0 = std::max(0, int(std::floor((x0 - xl) / bw)));
    int bx1 = std::min(M - 1, int(std::floor((x1 - xl) / bw)));
    int by0 = std::max(0, int(std::floor((y0 - yl) / bh)));
    int by1 = std::min(M - 1, int(std::floor((y1 - yl) / bh)));
    for (int bx = bx0; bx <= bx1; ++bx) {
      double ox = std::min(x1, xl + (bx + 1) * bw) - std::max(x0, xl + bx * bw);
      if (ox <= 0) continue;
      for (int by = by0; by <= by1; ++by) {
        double oy = std::min(y1, yl + (by + 1) * bh) - std::max(y0, yl + by * bh);
        if (oy <= 0) continue;
        f(size_t(bx) * size_t(M) + size_t(by), ox * oy);
      }
    }
  }

  // rho -> field (ex, ey): solve the Poisson equation with the DCT.
  void solve() {
    double ba = bw * bh;
    for (size_t k = 0; k < rho.size(); ++k) rho[k] = (mov[k] + fixed[k]) / ba;
    // a = (4/M^2) C rho C^T with the u=0 / v=0 terms halved
    matmul(C, rho, t1, M);
    matmul(t1, CT, a, M);
    double s = 4.0 / (double(M) * M);
    for (int u = 0; u < M; ++u)
      for (int v = 0; v < M; ++v) {
        double k = s * (u == 0 ? 0.5 : 1.0) * (v == 0 ? 0.5 : 1.0);
        a[size_t(u) * size_t(M) + size_t(v)] *= k;
      }
    // ex = S^T Bx C, ey = C^T By S with Bx = a wu / (wu^2 + wv^2), By = a wv / (...)
    std::vector<double>& bx = t1;
    std::vector<double>& by = t2;
    for (int u = 0; u < M; ++u)
      for (int v = 0; v < M; ++v) {
        size_t k = size_t(u) * size_t(M) + size_t(v);
        double w2 = wu[size_t(u)] * wu[size_t(u)] + wv[size_t(v)] * wv[size_t(v)];
        if (u == 0 && v == 0) {
          bx[k] = by[k] = 0;
          continue;
        }
        bx[k] = a[k] * wu[size_t(u)] / w2;
        by[k] = a[k] * wv[size_t(v)] / w2;
      }
    std::vector<double> tmp(bx.size());
    matmul(ST, bx, tmp, M);
    matmul(tmp, C, ex, M);
    matmul(CT, by, tmp, M);
    matmul(tmp, S, ey, M);
  }
};

// ------------------------------------------------------------ objects

struct Obj {
  double w = 0, h = 0;    // real size
  double sw = 0, sh = 0;  // smoothed size (at least sqrt(2) bins)
  double scale = 1;       // density scale = area / smoothed area
  double area = 0;
  int npins = 0;
  int cell = -1;  // -1 for fillers
};

double clampd(double v, double lo, double hi) { return std::max(lo, std::min(hi, v)); }

// ------------------------------------------------------------ B2B initial placement

struct Sparse {
  std::vector<std::vector<std::pair<int, double>>> rows;  // off-diagonal
  std::vector<double> diag, rhs;
  void reset(size_t n) {
    rows.assign(n, {});
    diag.assign(n, 0);
    rhs.assign(n, 0);
  }
};

void cg_solve(const Sparse& A, std::vector<double>& x, int max_it, double tol) {
  size_t n = x.size();
  std::vector<double> r(n), z(n), p(n), Ap(n);
  auto mul = [&](const std::vector<double>& v, std::vector<double>& out) {
    for (size_t i = 0; i < n; ++i) {
      double s = A.diag[i] * v[i];
      for (auto& [j, w] : A.rows[i]) s += w * v[size_t(j)];
      out[i] = s;
    }
  };
  mul(x, Ap);
  double bn = 0;
  for (size_t i = 0; i < n; ++i) {
    r[i] = A.rhs[i] - Ap[i];
    bn += A.rhs[i] * A.rhs[i];
  }
  bn = std::sqrt(bn) + 1e-30;
  for (size_t i = 0; i < n; ++i) z[i] = r[i] / A.diag[i];
  p = z;
  double rz = 0;
  for (size_t i = 0; i < n; ++i) rz += r[i] * z[i];
  for (int it = 0; it < max_it; ++it) {
    mul(p, Ap);
    double pAp = 0;
    for (size_t i = 0; i < n; ++i) pAp += p[i] * Ap[i];
    if (pAp <= 0) break;
    double alpha = rz / pAp, rn = 0;
    for (size_t i = 0; i < n; ++i) {
      x[i] += alpha * p[i];
      r[i] -= alpha * Ap[i];
      rn += r[i] * r[i];
    }
    if (std::sqrt(rn) / bn < tol) break;
    for (size_t i = 0; i < n; ++i) z[i] = r[i] / A.diag[i];
    double rz2 = 0;
    for (size_t i = 0; i < n; ++i) rz2 += r[i] * z[i];
    double beta = rz2 / rz;
    rz = rz2;
    for (size_t i = 0; i < n; ++i) p[i] = z[i] + beta * p[i];
  }
}

// One dimension of the B2B model. pos: movable cell centers (index = movable
// order), var_of: cell -> movable index or -1.
void b2b_pass(const Db& db, const std::vector<int>& var_of, std::vector<double>& pos, bool xdim, int max_deg,
              double eps) {
  size_t n = pos.size();
  Sparse A;
  A.reset(n);
  struct P {
    int var;
    double coord, off;  // coord: absolute pin coordinate (fixed) or cell center + off
  };
  std::vector<P> ps;
  for (const Net& net : db.nets) {
    size_t deg = net.pins.size();
    if (deg < 2 || int(deg) > max_deg) continue;
    ps.clear();
    for (int pi : net.pins) {
      const Pin& p = db.pins[size_t(pi)];
      const Cell& c = db.cells[size_t(p.cell)];
      int v = var_of[size_t(p.cell)];
      double off = xdim ? p.dx - c.w / 2 : p.dy - c.h / 2;
      double coord = v >= 0 ? pos[size_t(v)] + off : (xdim ? db.pin_x(p) : db.pin_y(p));
      ps.push_back({v, coord, off});
    }
    size_t lo = 0, hi = 0;
    for (size_t k = 1; k < ps.size(); ++k) {
      if (ps[k].coord < ps[lo].coord) lo = k;
      if (ps[k].coord > ps[hi].coord) hi = k;
    }
    if (lo == hi) hi = (lo + 1) % ps.size();
    double base = net.weight * 2.0 / double(deg - 1);
    auto connect = [&](const P& a, const P& b) {
      double w = base / std::max(std::abs(a.coord - b.coord), eps);
      if (a.var >= 0 && b.var >= 0) {
        if (a.var == b.var) return;
        A.diag[size_t(a.var)] += w;
        A.diag[size_t(b.var)] += w;
        A.rows[size_t(a.var)].push_back({b.var, -w});
        A.rows[size_t(b.var)].push_back({a.var, -w});
        A.rhs[size_t(a.var)] += -w * (a.off - b.off);
        A.rhs[size_t(b.var)] += -w * (b.off - a.off);
      } else if (a.var >= 0) {
        A.diag[size_t(a.var)] += w;
        A.rhs[size_t(a.var)] += w * (b.coord - a.off);
      } else if (b.var >= 0) {
        A.diag[size_t(b.var)] += w;
        A.rhs[size_t(b.var)] += w * (a.coord - b.off);
      }
    };
    for (size_t k = 0; k < ps.size(); ++k) {
      if (k != lo) connect(ps[k], ps[lo]);
      if (k != hi && k != lo) connect(ps[k], ps[hi]);
    }
  }
  for (size_t i = 0; i < n; ++i)
    if (A.diag[i] <= 0) A.diag[i] = 1e-9;  // unconnected cell: stays put
  cg_solve(A, pos, 300, 1e-6);
}

}  // namespace

double density_overflow(const Db& db, double target, int M) {
  Grid g;
  g.init(db.core, M);
  double ba = g.bw * g.bh, area = 0;
  for (const Cell& c : db.cells) {
    if (c.w <= 0 || c.h <= 0) continue;
    if (c.fixed) {
      g.for_overlap(c.x, c.y, c.x + c.w, c.y + c.h, [&](size_t k, double ov) { g.fixed[k] += ov * target; });
    } else {
      area += c.w * c.h;
      g.for_overlap(c.x, c.y, c.x + c.w, c.y + c.h, [&](size_t k, double ov) { g.mov[k] += ov; });
    }
  }
  double over = 0;
  for (size_t k = 0; k < g.mov.size(); ++k) over += std::max(0.0, g.mov[k] + std::min(g.fixed[k], ba * target) - ba * target);
  return area > 0 ? over / area : 0;
}

GpResult global_place(Db& db, const GpOptions& opt) {
  auto t0 = std::chrono::steady_clock::now();
  GpResult res;
  const std::vector<int>& mv = db.movable;
  size_t nm = mv.size();
  if (nm == 0) return res;
  std::vector<int> var_of(db.cells.size(), -1);
  for (size_t i = 0; i < nm; ++i) var_of[size_t(mv[i])] = int(i);

  // ---------------- quadratic start
  std::vector<double> px(nm), py(nm);
  for (size_t i = 0; i < nm; ++i) {
    const Cell& c = db.cells[size_t(mv[i])];
    px[i] = c.x + c.w / 2;
    py[i] = c.y + c.h / 2;
  }
  double eps = db.row_h;
  for (int it = 0; it < opt.b2b_iters; ++it) {
    b2b_pass(db, var_of, px, true, opt.b2b_max_degree, eps);
    b2b_pass(db, var_of, py, false, opt.b2b_max_degree, eps);
    for (size_t i = 0; i < nm; ++i) {
      Cell& c = db.cells[size_t(mv[i])];
      px[i] = clampd(px[i], db.core.xl + c.w / 2, db.core.xh - c.w / 2);
      py[i] = clampd(py[i], db.core.yl + c.h / 2, db.core.yh - c.h / 2);
      c.x = px[i] - c.w / 2;
      c.y = py[i] - c.h / 2;
    }
    if (opt.verbose) std::printf("  b2b %d  hpwl %.4g um\n", it, db.hpwl() / double(db.dbu));
  }

  // ---------------- objects: movable cells + fillers
  std::vector<Obj> obj;
  double mov_area = 0;
  for (size_t i = 0; i < nm; ++i) {
    const Cell& c = db.cells[size_t(mv[i])];
    Obj o;
    o.w = c.w;
    o.h = c.h;
    o.area = c.w * c.h;
    o.cell = mv[i];
    o.npins = int(db.cell_pins[size_t(mv[i])].size());
    obj.push_back(o);
    mov_area += o.area;
  }
  double fixed_area = 0;
  for (const Cell& c : db.cells) {
    if (!c.fixed || c.w <= 0 || c.h <= 0) continue;
    double ox = std::min(c.x + c.w, db.core.xh) - std::max(c.x, db.core.xl);
    double oy = std::min(c.y + c.h, db.core.yh) - std::max(c.y, db.core.yl);
    if (ox > 0 && oy > 0) fixed_area += ox * oy;
  }
  double free_area = db.core.w() * db.core.h() - fixed_area;
  double fill_area = opt.target_density * free_area - mov_area;
  std::vector<double> widths;
  double hsum = 0;
  for (const Obj& o : obj) {
    widths.push_back(o.w);
    hsum += o.h;
  }
  std::sort(widths.begin(), widths.end());
  double fw = 0;
  size_t a10 = widths.size() / 10, b90 = widths.size() - widths.size() / 10;
  for (size_t k = a10; k < b90; ++k) fw += widths[k];
  fw /= double(std::max<size_t>(1, b90 - a10));
  double fh = hsum / double(obj.size());
  size_t nfill = fill_area > 0 ? size_t(fill_area / (fw * fh)) : 0;
  // std::mt19937 output is fixed by the standard; the distributions are not,
  // so map it to [lo, hi) by hand to get the same fillers on every platform.
  std::mt19937 rng(opt.seed);
  auto uniform = [&rng](double lo, double hi) { return lo + (hi - lo) * (double(rng()) / 4294967296.0); };
  const double fxl = db.core.xl + fw / 2, fxh = db.core.xh - fw / 2;
  const double fyl = db.core.yl + fh / 2, fyh = db.core.yh - fh / 2;
  for (size_t k = 0; k < nfill; ++k) {
    Obj o;
    o.w = fw;
    o.h = fh;
    o.area = fw * fh;
    obj.push_back(o);
  }
  size_t N = obj.size();

  int M = opt.bins;
  if (M <= 0) {
    double s = std::sqrt(double(N));
    M = 1 << int(std::lround(std::log2(std::max(16.0, s))));
    M = std::max(16, std::min(512, M));
  }
  Grid g;
  g.init(db.core, M);
  double ba = g.bw * g.bh;
  for (const Cell& c : db.cells) {
    if (!c.fixed || c.w <= 0 || c.h <= 0) continue;
    g.for_overlap(c.x, c.y, c.x + c.w, c.y + c.h,
                  [&](size_t k, double ov) { g.fixed[k] += ov * opt.target_density; });
  }
  for (double& f : g.fixed) f = std::min(f, ba * opt.target_density);
  const double sq2 = std::sqrt(2.0);
  for (Obj& o : obj) {
    o.sw = std::max(o.w, sq2 * g.bw);
    o.sh = std::max(o.h, sq2 * g.bh);
    o.scale = (o.w * o.h) / (o.sw * o.sh);
  }
  if (opt.verbose)
    std::printf("  global: %zu cells, %zu fillers, %dx%d bins, target density %.2f, utilization %.3f\n", nm, nfill,
                M, M, opt.target_density, mov_area / free_area);

  // positions (centers): u = current solution, v = reference (lookahead)
  std::vector<double> ux_(N), uy_(N);
  for (size_t i = 0; i < nm; ++i) {
    ux_[i] = px[i];
    uy_[i] = py[i];
  }
  for (size_t i = nm; i < N; ++i) {
    ux_[i] = uniform(fxl, fxh);
    uy_[i] = uniform(fyl, fyh);
  }

  // pin offsets from the cell center (orientation N)
  std::vector<double> poff_x(db.pins.size()), poff_y(db.pins.size());
  std::vector<int> pvar(db.pins.size());
  for (size_t p = 0; p < db.pins.size(); ++p) {
    const Pin& pin = db.pins[p];
    const Cell& c = db.cells[size_t(pin.cell)];
    pvar[p] = var_of[size_t(pin.cell)];
    poff_x[p] = pin.dx - c.w / 2;
    poff_y[p] = pin.dy - c.h / 2;
  }
  std::vector<double> fixed_px(db.pins.size()), fixed_py(db.pins.size());
  for (size_t p = 0; p < db.pins.size(); ++p) {
    fixed_px[p] = db.pin_x(db.pins[p]);
    fixed_py[p] = db.pin_y(db.pins[p]);
  }

  if (opt.gpu) {
    std::string why;
    if (!gpu_available(&why)) throw std::runtime_error("-gpu: " + why);
    NesterovInput in;
    in.nm = nm;
    in.N = N;
    for (const Obj& o : obj) {
      in.w.push_back(o.w);
      in.h.push_back(o.h);
      in.sw.push_back(o.sw);
      in.sh.push_back(o.sh);
      in.scale.push_back(o.scale);
      in.area.push_back(o.area);
      in.npins.push_back(o.npins);
    }
    in.ux = ux_;
    in.uy = uy_;
    in.pvar = pvar;
    in.poffx = poff_x;
    in.poffy = poff_y;
    in.fixx = fixed_px;
    in.fixy = fixed_py;
    in.net_start.push_back(0);
    for (const Net& net : db.nets) {
      for (int p : net.pins) in.net_pins.push_back(p);
      in.net_start.push_back(int(in.net_pins.size()));
      in.net_w.push_back(net.weight);
    }
    in.M = M;
    in.gxl = g.xl;
    in.gyl = g.yl;
    in.bw = g.bw;
    in.bh = g.bh;
    in.W = g.W;
    in.H = g.H;
    in.fixed = g.fixed;
    in.cxl = db.core.xl;
    in.cxh = db.core.xh;
    in.cyl = db.core.yl;
    in.cyh = db.core.yh;
    in.target = opt.target_density;
    in.mov_area = mov_area;
    in.init_lambda_ratio = opt.init_lambda_ratio;
    in.stop_overflow = opt.stop_overflow;
    in.max_iters = opt.max_iters;
    in.verbose = opt.verbose;
    in.fp64 = opt.gpu_fp64;
    in.dbu = double(db.dbu);
    in.checkpoints = opt.checkpoints;
    if (opt.on_checkpoint)
      in.on_checkpoint = [&](const std::vector<double>& X, const std::vector<double>& Y, double tau,
                             std::vector<double>& net_w) {
        for (size_t i = 0; i < nm; ++i) {
          Cell& c = db.cells[size_t(obj[i].cell)];
          c.x = X[i] - c.w / 2;
          c.y = Y[i] - c.h / 2;
        }
        opt.on_checkpoint(db, tau);
        for (size_t n = 0; n < db.nets.size(); ++n) net_w[n] = db.nets[n].weight;
      };
    NesterovOutput out;
    nesterov_gpu(in, out, opt.profile);
    for (size_t i = 0; i < nm; ++i) {
      Cell& c = db.cells[size_t(obj[i].cell)];
      c.x = out.ux[i] - c.w / 2;
      c.y = out.uy[i] - c.h / 2;
    }
    res.iters = out.iters;
    res.overflow = out.overflow;
    res.hpwl = db.hpwl();
    res.nesterov_seconds = out.seconds;
    res.t_wl = out.t_wl;
    res.t_density = out.t_density;
    res.t_dct = out.t_dct;
    res.device = out.device + (opt.gpu_fp64 ? " fp64" : " fp32");
    res.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (opt.verbose)
      std::printf("  global done (%s): %d iterations, overflow %.3f, hpwl %.5g um, Nesterov %.2f s, total %.1f s\n",
                  res.device.c_str(), res.iters, res.overflow, res.hpwl / double(db.dbu), res.nesterov_seconds,
                  res.seconds);
    return res;
  }

  using sclk = std::chrono::steady_clock;
  auto lap = [](sclk::time_point t) { return std::chrono::duration<double>(sclk::now() - t).count(); };
  double t_wl = 0, t_den = 0, t_dct = 0;

  double gamma = 0;
  std::vector<double> pinx, piny, ex_, ey_;
  // gradient of the weighted WA wirelength at (X, Y) into (gx, gy) for movable cells
  auto wl_grad = [&](const std::vector<double>& X, const std::vector<double>& Y, std::vector<double>& gx,
                     std::vector<double>& gy) {
    auto tw = sclk::now();
    std::fill(gx.begin(), gx.end(), 0.0);
    std::fill(gy.begin(), gy.end(), 0.0);
    for (const Net& net : db.nets) {
      size_t d = net.pins.size();
      pinx.resize(d);
      piny.resize(d);
      for (int dim = 0; dim < 2; ++dim) {
        std::vector<double>& pc = dim == 0 ? pinx : piny;
        double mx = -1e300, mn = 1e300;
        for (size_t k = 0; k < d; ++k) {
          int p = net.pins[k];
          int v = pvar[size_t(p)];
          double c = dim == 0 ? (v >= 0 ? X[size_t(v)] + poff_x[size_t(p)] : fixed_px[size_t(p)])
                              : (v >= 0 ? Y[size_t(v)] + poff_y[size_t(p)] : fixed_py[size_t(p)]);
          pc[k] = c;
          mx = std::max(mx, c);
          mn = std::min(mn, c);
        }
        double ref = 0.5 * (mx + mn);
        double sp = 0, xp = 0, sn = 0, xn = 0;
        ex_.resize(d);
        ey_.resize(d);
        for (size_t k = 0; k < d; ++k) {
          double e1 = std::exp((pc[k] - mx) / gamma), e2 = std::exp((mn - pc[k]) / gamma);
          ex_[k] = e1;
          ey_[k] = e2;
          double c = pc[k] - ref;
          sp += e1;
          xp += c * e1;
          sn += e2;
          xn += c * e2;
        }
        std::vector<double>& G = dim == 0 ? gx : gy;
        for (size_t k = 0; k < d; ++k) {
          int v = pvar[size_t(net.pins[k])];
          if (v < 0) continue;
          double c = pc[k] - ref;
          double gp = ex_[k] * ((1 + c / gamma) * sp - xp / gamma) / (sp * sp);
          double gn = ey_[k] * ((1 - c / gamma) * sn + xn / gamma) / (sn * sn);
          G[size_t(v)] += net.weight * (gp - gn);
        }
      }
    }
    if (opt.profile) t_wl += lap(tw);
  };

  // density: deposit, solve, gradient for all objects; returns overflow
  auto density_grad = [&](const std::vector<double>& X, const std::vector<double>& Y, std::vector<double>& gx,
                          std::vector<double>& gy) {
    auto td = sclk::now();
    std::fill(g.mov.begin(), g.mov.end(), 0.0);
    for (size_t i = 0; i < N; ++i) {
      const Obj& o = obj[i];
      g.for_overlap(X[i] - o.sw / 2, Y[i] - o.sh / 2, X[i] + o.sw / 2, Y[i] + o.sh / 2,
                    [&](size_t k, double ov) { g.mov[k] += ov * o.scale; });
    }
    if (opt.profile) t_den += lap(td);
    td = sclk::now();
    g.solve();
    if (opt.profile) t_dct += lap(td);
    td = sclk::now();
    for (size_t i = 0; i < N; ++i) {
      const Obj& o = obj[i];
      double fx = 0, fy = 0;
      g.for_overlap(X[i] - o.sw / 2, Y[i] - o.sh / 2, X[i] + o.sw / 2, Y[i] + o.sh / 2, [&](size_t k, double ov) {
        fx += ov * o.scale * g.ex[k];
        fy += ov * o.scale * g.ey[k];
      });
      gx[i] = -fx;  // the field pushes cells apart: gradient of the energy is -q * E
      gy[i] = -fy;
    }
    if (opt.profile) t_den += lap(td);
  };

  // overflow from real cells only (fillers excluded)
  auto overflow_of = [&](const std::vector<double>& X, const std::vector<double>& Y) {
    std::vector<double>& m = g.t1;
    std::fill(m.begin(), m.end(), 0.0);
    for (size_t i = 0; i < nm; ++i) {
      const Obj& o = obj[i];
      g.for_overlap(X[i] - o.w / 2, Y[i] - o.h / 2, X[i] + o.w / 2, Y[i] + o.h / 2,
                    [&](size_t k, double ov) { m[k] += ov; });
    }
    double over = 0;
    for (size_t k = 0; k < m.size(); ++k) over += std::max(0.0, m[k] + g.fixed[k] - ba * opt.target_density);
    return over / mov_area;
  };

  auto hpwl_of = [&](const std::vector<double>& X, const std::vector<double>& Y) {
    double s = 0;
    for (const Net& net : db.nets) {
      double xl = 1e300, xh = -1e300, yl = 1e300, yh = -1e300;
      for (int p : net.pins) {
        int v = pvar[size_t(p)];
        double x = v >= 0 ? X[size_t(v)] + poff_x[size_t(p)] : fixed_px[size_t(p)];
        double y = v >= 0 ? Y[size_t(v)] + poff_y[size_t(p)] : fixed_py[size_t(p)];
        xl = std::min(xl, x);
        xh = std::max(xh, x);
        yl = std::min(yl, y);
        yh = std::max(yh, y);
      }
      s += (xh - xl) + (yh - yl);
    }
    return s;
  };

  auto set_gamma = [&](double tau) {
    double t = clampd(tau, 0.1, 1.0);
    gamma = 4.0 * 0.5 * (g.bw + g.bh) * std::pow(10.0, (t - 0.1) * 20.0 / 9.0 - 1.0);
  };

  std::vector<double> wgx(nm), wgy(nm), dgx(N), dgy(N);
  double lambda = 0;
  // total preconditioned gradient at (X, Y)
  auto grad = [&](const std::vector<double>& X, const std::vector<double>& Y, std::vector<double>& GX,
                  std::vector<double>& GY) {
    wl_grad(X, Y, wgx, wgy);
    density_grad(X, Y, dgx, dgy);
    for (size_t i = 0; i < N; ++i) {
      double wx = i < nm ? wgx[i] : 0, wy = i < nm ? wgy[i] : 0;
      double pre = (i < nm ? obj[i].npins : 0) / gamma + lambda * obj[i].area;
      if (pre <= 0) pre = 1;
      GX[i] = (wx + lambda * dgx[i]) / pre;
      GY[i] = (wy + lambda * dgy[i]) / pre;
    }
  };

  auto clamp_all = [&](std::vector<double>& X, std::vector<double>& Y) {
    for (size_t i = 0; i < N; ++i) {
      X[i] = clampd(X[i], db.core.xl + obj[i].w / 2, db.core.xh - obj[i].w / 2);
      Y[i] = clampd(Y[i], db.core.yl + obj[i].h / 2, db.core.yh - obj[i].h / 2);
    }
  };

  auto write_back = [&](const std::vector<double>& X, const std::vector<double>& Y) {
    for (size_t i = 0; i < nm; ++i) {
      Cell& c = db.cells[size_t(obj[i].cell)];
      c.x = X[i] - c.w / 2;
      c.y = Y[i] - c.h / 2;
    }
  };

  // initial lambda from the gradient magnitudes
  auto t_nesterov = sclk::now();
  double tau = overflow_of(ux_, uy_);
  set_gamma(tau);
  wl_grad(ux_, uy_, wgx, wgy);
  density_grad(ux_, uy_, dgx, dgy);
  double sw = 0, sd = 0;
  for (size_t i = 0; i < nm; ++i) sw += std::abs(wgx[i]) + std::abs(wgy[i]);
  for (size_t i = 0; i < N; ++i) sd += std::abs(dgx[i]) + std::abs(dgy[i]);
  lambda = sd > 0 ? opt.init_lambda_ratio * sw / sd : 1.0;

  std::vector<double> vx = ux_, vy = uy_;  // reference
  std::vector<double> gvx(N), gvy(N);
  grad(vx, vy, gvx, gvy);
  // previous reference point for the first step-length estimate
  std::vector<double> pvx(N), pvy(N), gpx(N), gpy(N);
  for (size_t i = 0; i < N; ++i) {
    pvx[i] = vx[i] - 0.044 * g.bw * (gvx[i] > 0 ? 1 : -1) * (gvx[i] != 0);
    pvy[i] = vy[i] - 0.044 * g.bh * (gvy[i] > 0 ? 1 : -1) * (gvy[i] != 0);
  }
  clamp_all(pvx, pvy);
  grad(pvx, pvy, gpx, gpy);
  auto step_est = [&](const std::vector<double>& ax, const std::vector<double>& ay, const std::vector<double>& bx,
                      const std::vector<double>& by, const std::vector<double>& gax, const std::vector<double>& gay,
                      const std::vector<double>& gbx, const std::vector<double>& gby) {
    double dn = 0, gn = 0;
    for (size_t i = 0; i < N; ++i) {
      dn += (ax[i] - bx[i]) * (ax[i] - bx[i]) + (ay[i] - by[i]) * (ay[i] - by[i]);
      gn += (gax[i] - gbx[i]) * (gax[i] - gbx[i]) + (gay[i] - gby[i]) * (gay[i] - gby[i]);
    }
    return gn > 0 ? std::sqrt(dn / gn) : 0.0;
  };
  double alpha = step_est(vx, vy, pvx, pvy, gvx, gvy, gpx, gpy);
  if (!(alpha > 0)) alpha = 0.01 * g.bw;

  double ak = 1.0;
  double hp_prev = hpwl_of(ux_, uy_);
  double ref_delta = 0.003 * std::max(hp_prev, 1.0);  // HPWL change that counts as "large"
  std::vector<double> nux(N), nuy(N), nvx(N), nvy(N), gnx(N), gny(N);
  size_t next_cp = 0;
  std::vector<double> cps = opt.checkpoints;
  std::sort(cps.rbegin(), cps.rend());
  int it = 0;
  for (; it < opt.max_iters; ++it) {
    double ak1 = (1 + std::sqrt(4 * ak * ak + 1)) / 2;
    double coef = (ak - 1) / ak1;
    double alpha_new = alpha;
    for (int bt = 0; bt < 10; ++bt) {
      for (size_t i = 0; i < N; ++i) {
        nux[i] = vx[i] - alpha * gvx[i];
        nuy[i] = vy[i] - alpha * gvy[i];
      }
      clamp_all(nux, nuy);
      for (size_t i = 0; i < N; ++i) {
        nvx[i] = nux[i] + coef * (nux[i] - ux_[i]);
        nvy[i] = nuy[i] + coef * (nuy[i] - uy_[i]);
      }
      clamp_all(nvx, nvy);
      grad(nvx, nvy, gnx, gny);
      alpha_new = step_est(nvx, nvy, vx, vy, gnx, gny, gvx, gvy);
      if (alpha_new > 0.95 * alpha) break;
      alpha = alpha_new;
    }
    std::swap(ux_, nux);
    std::swap(uy_, nuy);
    std::swap(vx, nvx);
    std::swap(vy, nvy);
    std::swap(gvx, gnx);
    std::swap(gvy, gny);
    alpha = alpha_new;
    ak = ak1;

    tau = overflow_of(ux_, uy_);
    set_gamma(tau);
    double hp = hpwl_of(ux_, uy_);
    double p = (hp - hp_prev) / ref_delta;
    double mu = p < 0 ? 1.1 : std::max(0.95, std::pow(1.1, 1 - p));
    lambda *= mu;
    hp_prev = hp;
    if (opt.verbose && (it % 50 == 0))
      std::printf("  iter %4d  overflow %.3f  hpwl %.5g um  lambda %.3g  gamma %.3g\n", it, tau, hp / double(db.dbu),
                  lambda, gamma);
    while (next_cp < cps.size() && tau < cps[next_cp]) {
      if (opt.on_checkpoint) {
        write_back(ux_, uy_);
        opt.on_checkpoint(db, tau);
      }
      ++next_cp;
    }
    if (tau < opt.stop_overflow) break;
    if (!std::isfinite(hp)) break;
  }
  res.nesterov_seconds = lap(t_nesterov);
  res.t_wl = t_wl;
  res.t_density = t_den;
  res.t_dct = t_dct;
  res.device = "cpu";
  write_back(ux_, uy_);
  if (std::getenv("PL_DEBUG")) {  // where is the remaining overflow?
    std::vector<double>& m = g.t1;
    std::fill(m.begin(), m.end(), 0.0);
    for (size_t i = 0; i < nm; ++i) {
      const Obj& o = obj[i];
      g.for_overlap(ux_[i] - o.w / 2, uy_[i] - o.h / 2, ux_[i] + o.w / 2, uy_[i] + o.h / 2,
                    [&](size_t k, double ov) { m[k] += ov; });
    }
    std::vector<std::pair<double, size_t>> bins;
    for (size_t k = 0; k < m.size(); ++k) {
      double over = m[k] + g.fixed[k] - ba * opt.target_density;
      if (over > 0) bins.push_back({over, k});
    }
    std::sort(bins.rbegin(), bins.rend());
    double tot = 0;
    for (auto& b : bins) tot += b.first;
    std::printf("  debug: %zu overflowing bins, total %.3g\n", bins.size(), tot / mov_area);
    for (size_t t = 0; t < std::min<size_t>(12, bins.size()); ++t) {
      size_t k = bins[t].second;
      int bx = int(k / size_t(M)), by = int(k % size_t(M));
      std::printf("    bin (%d,%d) over %.2f of bin, movable %.2f fixed %.2f\n", bx, by, bins[t].first / ba, m[k] / ba,
                  g.fixed[k] / ba);
    }
  }
  res.iters = it;
  res.overflow = tau;
  res.hpwl = db.hpwl();
  res.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  if (opt.verbose)
    std::printf("  global done (cpu): %d iterations, overflow %.3f, hpwl %.5g um, Nesterov %.2f s, total %.1f s\n", it,
                tau, res.hpwl / double(db.dbu), res.nesterov_seconds, res.seconds);
  return res;
}

}  // namespace pl
