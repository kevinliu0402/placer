// GPU Nesterov loop; see gp_gpu.h. Mirrors the CPU loop in gp.cpp step by step.
#include <cublas_v2.h>
#include <cuda_runtime.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

#include "gp_gpu.h"

namespace pl {

namespace {

void ck(cudaError_t e, const char* what) {
  if (e != cudaSuccess) throw std::runtime_error(std::string("CUDA ") + what + ": " + cudaGetErrorString(e));
}
void ckb(cublasStatus_t s, const char* what) {
  if (s != CUBLAS_STATUS_SUCCESS) throw std::runtime_error(std::string("cuBLAS ") + what + " failed");
}

constexpr int kBlock = 256;
int blocks_for(size_t n) { return int(std::min<size_t>((n + kBlock - 1) / kBlock, 4096)); }

template <class T>
struct DevBuf {
  T* p = nullptr;
  size_t n = 0;
  DevBuf() = default;
  explicit DevBuf(size_t n_) { alloc(n_); }
  DevBuf(const DevBuf&) = delete;
  DevBuf& operator=(const DevBuf&) = delete;
  ~DevBuf() { cudaFree(p); }
  void alloc(size_t n_) {
    n = n_;
    if (n) ck(cudaMalloc(&p, n * sizeof(T)), "malloc");
  }
  template <class U>
  void upload(const std::vector<U>& v) {
    std::vector<T> t(v.begin(), v.end());
    if (n != t.size()) {
      cudaFree(p);
      p = nullptr;
      alloc(t.size());
    }
    if (n) ck(cudaMemcpy(p, t.data(), n * sizeof(T), cudaMemcpyHostToDevice), "upload");
  }
  std::vector<double> download() const {
    std::vector<T> t(n);
    if (n) ck(cudaMemcpy(t.data(), p, n * sizeof(T), cudaMemcpyDeviceToHost), "download");
    return std::vector<double>(t.begin(), t.end());
  }
  void zero() {
    if (n) ck(cudaMemset(p, 0, n * sizeof(T)), "memset");
  }
};

// ---------------------------------------------------------------- reductions

__device__ double block_sum(double v) {
  __shared__ double s[kBlock];
  s[threadIdx.x] = v;
  __syncthreads();
  for (int o = kBlock / 2; o > 0; o >>= 1) {
    if (threadIdx.x < o) s[threadIdx.x] += s[threadIdx.x + o];
    __syncthreads();
  }
  double r = s[0];
  __syncthreads();
  return r;
}

// out[0] += sum |a| + |b|
template <class T>
__global__ void k_abssum(const T* a, const T* b, size_t n, double* out) {
  double acc = 0;
  for (size_t i = blockIdx.x * size_t(blockDim.x) + threadIdx.x; i < n; i += size_t(gridDim.x) * blockDim.x)
    acc += fabs(double(a[i])) + fabs(double(b[i]));
  double s = block_sum(acc);
  if (threadIdx.x == 0) atomicAdd(out, s);
}

// out[0] += |A - B|^2, out[1] += |GA - GB|^2 over x and y
template <class T>
__global__ void k_step(const T* ax, const T* ay, const T* bx, const T* by, const T* gax, const T* gay,
                       const T* gbx, const T* gby, size_t n, double* out) {
  double dn = 0, gn = 0;
  for (size_t i = blockIdx.x * size_t(blockDim.x) + threadIdx.x; i < n; i += size_t(gridDim.x) * blockDim.x) {
    double dx = double(ax[i]) - double(bx[i]), dy = double(ay[i]) - double(by[i]);
    double gx = double(gax[i]) - double(gbx[i]), gy = double(gay[i]) - double(gby[i]);
    dn += dx * dx + dy * dy;
    gn += gx * gx + gy * gy;
  }
  double s1 = block_sum(dn);
  double s2 = block_sum(gn);
  if (threadIdx.x == 0) {
    atomicAdd(out, s1);
    atomicAdd(out + 1, s2);
  }
}

// ---------------------------------------------------------------- wirelength

template <class T>
__device__ inline T pin_coord(int p, const int* pvar, const T* X, const T* poff, const T* fix) {
  int v = pvar[p];
  return v >= 0 ? X[v] + poff[p] : fix[p];
}

template <class V>
__device__ inline V warp_sum(V v) {
  for (int o = 16; o > 0; o >>= 1) v += __shfl_xor_sync(0xffffffffu, v, o);
  return v;
}
template <class V>
__device__ inline V warp_max(V v) {
  for (int o = 16; o > 0; o >>= 1) v = max(v, __shfl_xor_sync(0xffffffffu, v, o));
  return v;
}
template <class V>
__device__ inline V warp_min(V v) {
  for (int o = 16; o > 0; o >>= 1) v = min(v, __shfl_xor_sync(0xffffffffu, v, o));
  return v;
}

// One warp per net (a thread per net serializes the clock and reset nets):
// weighted-average wirelength gradient in x and y, in the working precision T
// (fp64 arithmetic is 1/32 rate on a T4). Coordinates are taken relative to the
// net's center so float keeps its digits.
template <class T>
__global__ void k_wl_grad(int nnets, const int* ns, const int* np, const T* nw, const int* pvar, const T* X,
                          const T* Y, const T* poffx, const T* poffy, const T* fixx, const T* fixy, double gamma, T* gx,
                          T* gy) {
  int n = int((blockIdx.x * size_t(blockDim.x) + threadIdx.x) >> 5), lane = threadIdx.x & 31;
  if (n >= nnets) return;  // warp-uniform
  int b = ns[n], e = ns[n + 1];
  if (e - b < 1) return;
  const T wgt = nw[n], ig = T(1.0 / gamma);
  for (int dim = 0; dim < 2; ++dim) {
    const T* C = dim == 0 ? X : Y;
    const T* off = dim == 0 ? poffx : poffy;
    const T* fix = dim == 0 ? fixx : fixy;
    T mx = T(-1e30), mn = T(1e30);
    for (int k = b + lane; k < e; k += 32) {
      T c = pin_coord(np[k], pvar, C, off, fix);
      mx = max(mx, c);
      mn = min(mn, c);
    }
    mx = warp_max(mx);
    mn = warp_min(mn);
    const T ref = T(0.5) * (mx + mn), hw = T(0.5) * (mx - mn);  // c - mx = d - hw, mn - c = -d - hw
    T sp = 0, xp = 0, sn = 0, xn = 0;
    for (int k = b + lane; k < e; k += 32) {
      T d = pin_coord(np[k], pvar, C, off, fix) - ref;
      T e1 = exp((d - hw) * ig), e2 = exp((-d - hw) * ig);
      sp += e1;
      xp += d * e1;
      sn += e2;
      xn += d * e2;
    }
    sp = warp_sum(sp);
    xp = warp_sum(xp);
    sn = warp_sum(sn);
    xn = warp_sum(xn);
    const T isp2 = T(1) / (sp * sp), isn2 = T(1) / (sn * sn);
    T* G = dim == 0 ? gx : gy;
    for (int k = b + lane; k < e; k += 32) {
      int p = np[k];
      int v = pvar[p];
      if (v < 0) continue;
      T d = pin_coord(p, pvar, C, off, fix) - ref;
      T e1 = exp((d - hw) * ig), e2 = exp((-d - hw) * ig);
      T gp = e1 * ((1 + d * ig) * sp - xp * ig) * isp2;
      T gn = e2 * ((1 - d * ig) * sn + xn * ig) * isn2;
      atomicAdd(&G[v], wgt * (gp - gn));
    }
  }
}

// One warp per net: HPWL summed into out[0].
template <class T>
__global__ void k_hpwl(int nnets, const int* ns, const int* np, const int* pvar, const T* X, const T* Y,
                       const T* poffx, const T* poffy, const T* fixx, const T* fixy, double* out) {
  int n = int((blockIdx.x * size_t(blockDim.x) + threadIdx.x) >> 5), lane = threadIdx.x & 31;
  if (n >= nnets) return;
  int b = ns[n], e = ns[n + 1];
  if (e <= b) return;
  double xl = 1e300, xh = -1e300, yl = 1e300, yh = -1e300;
  for (int k = b + lane; k < e; k += 32) {
    double x = pin_coord(np[k], pvar, X, poffx, fixx), y = pin_coord(np[k], pvar, Y, poffy, fixy);
    xl = fmin(xl, x);
    xh = fmax(xh, x);
    yl = fmin(yl, y);
    yh = fmax(yh, y);
  }
  xl = warp_min(xl);
  xh = warp_max(xh);
  yl = warp_min(yl);
  yh = warp_max(yh);
  if (lane == 0) atomicAdd(out, (xh - xl) + (yh - yl));
}

// ---------------------------------------------------------------- density

struct GridDev {
  int M;
  double xl, yl, bw, bh;
};

// Calls f(bin, overlap area) for each bin the rectangle overlaps (as Grid::for_overlap).
template <class F>
__device__ inline void for_overlap(const GridDev& g, double x0, double y0, double x1, double y1, F f) {
  int bx0 = max(0, int(floor((x0 - g.xl) / g.bw)));
  int bx1 = min(g.M - 1, int(floor((x1 - g.xl) / g.bw)));
  int by0 = max(0, int(floor((y0 - g.yl) / g.bh)));
  int by1 = min(g.M - 1, int(floor((y1 - g.yl) / g.bh)));
  for (int bx = bx0; bx <= bx1; ++bx) {
    double ox = fmin(x1, g.xl + (bx + 1) * g.bw) - fmax(x0, g.xl + bx * g.bw);
    if (ox <= 0) continue;
    for (int by = by0; by <= by1; ++by) {
      double oy = fmin(y1, g.yl + (by + 1) * g.bh) - fmax(y0, g.yl + by * g.bh);
      if (oy <= 0) continue;
      f(bx * g.M + by, ox * oy);
    }
  }
}

// Smoothed (sw x sh, scaled) or real (w x h) rectangles of objects [0, n) into grid m.
template <class T>
__global__ void k_deposit(GridDev g, size_t n, const T* X, const T* Y, const T* w, const T* h, const T* scale, T* m) {
  for (size_t i = blockIdx.x * size_t(blockDim.x) + threadIdx.x; i < n; i += size_t(gridDim.x) * blockDim.x) {
    double hw = 0.5 * double(w[i]), hh = 0.5 * double(h[i]);
    double s = scale ? double(scale[i]) : 1.0;
    double x = X[i], y = Y[i];
    for_overlap(g, x - hw, y - hh, x + hw, y + hh, [&](int k, double ov) { atomicAdd(&m[k], T(ov * s)); });
  }
}

template <class T>
__global__ void k_gather(GridDev g, size_t n, const T* X, const T* Y, const T* sw, const T* sh, const T* scale,
                         const T* ex, const T* ey, T* gx, T* gy) {
  for (size_t i = blockIdx.x * size_t(blockDim.x) + threadIdx.x; i < n; i += size_t(gridDim.x) * blockDim.x) {
    double hw = 0.5 * double(sw[i]), hh = 0.5 * double(sh[i]), s = scale[i];
    double x = X[i], y = Y[i], fx = 0, fy = 0;
    for_overlap(g, x - hw, y - hh, x + hw, y + hh, [&](int k, double ov) {
      fx += ov * s * double(ex[k]);
      fy += ov * s * double(ey[k]);
    });
    gx[i] = T(-fx);
    gy[i] = T(-fy);
  }
}

template <class T>
__global__ void k_rho(size_t n, const T* mov, const T* fixed, T inv_ba, T* rho) {
  for (size_t k = blockIdx.x * size_t(blockDim.x) + threadIdx.x; k < n; k += size_t(gridDim.x) * blockDim.x)
    rho[k] = (mov[k] + fixed[k]) * inv_ba;
}

// a -> (Bx, By): a scaled by 4/M^2 (halved at u=0, v=0), divided by wu^2 + wv^2.
template <class T>
__global__ void k_spectral(int M, const T* a, double W, double H, T* bx, T* by) {
  size_t n = size_t(M) * M;
  const double pi = 3.14159265358979323846;
  for (size_t k = blockIdx.x * size_t(blockDim.x) + threadIdx.x; k < n; k += size_t(gridDim.x) * blockDim.x) {
    int u = int(k / M), v = int(k % M);
    if (u == 0 && v == 0) {
      bx[k] = by[k] = 0;
      continue;
    }
    double s = 4.0 / (double(M) * M) * (u == 0 ? 0.5 : 1.0) * (v == 0 ? 0.5 : 1.0);
    double wu = pi * u / W, wv = pi * v / H;
    double w2 = wu * wu + wv * wv;
    double ak = double(a[k]) * s;
    bx[k] = T(ak * wu / w2);
    by[k] = T(ak * wv / w2);
  }
}

template <class T>
__global__ void k_overflow(size_t n, const T* m, const T* fixed, double cap, double* out) {
  double acc = 0;
  for (size_t k = blockIdx.x * size_t(blockDim.x) + threadIdx.x; k < n; k += size_t(gridDim.x) * blockDim.x)
    acc += fmax(0.0, double(m[k]) + double(fixed[k]) - cap);
  double s = block_sum(acc);
  if (threadIdx.x == 0) atomicAdd(out, s);
}

// ---------------------------------------------------------------- vector ops

// G = (wl + lambda * dens) / precond
template <class T>
__global__ void k_combine(size_t N, size_t nm, const T* wgx, const T* wgy, const T* dgx, const T* dgy, const T* npins,
                          const T* area, double gamma, double lambda, T* GX, T* GY) {
  for (size_t i = blockIdx.x * size_t(blockDim.x) + threadIdx.x; i < N; i += size_t(gridDim.x) * blockDim.x) {
    double wx = i < nm ? double(wgx[i]) : 0, wy = i < nm ? double(wgy[i]) : 0;
    double pre = (i < nm ? double(npins[i]) : 0) / gamma + lambda * double(area[i]);
    if (pre <= 0) pre = 1;
    GX[i] = T((wx + lambda * double(dgx[i])) / pre);
    GY[i] = T((wy + lambda * double(dgy[i])) / pre);
  }
}

template <class T>
__device__ inline T clampv(T v, T lo, T hi) {
  return v < lo ? lo : (v > hi ? hi : v);
}

// nu = clamp(v - alpha g); nv = clamp(nu + coef (nu - u))
template <class T>
__global__ void k_nesterov(size_t N, const T* vx, const T* vy, const T* gx, const T* gy, const T* ux, const T* uy,
                           const T* w, const T* h, double alpha, double coef, double cxl, double cxh, double cyl,
                           double cyh, T* nux, T* nuy, T* nvx, T* nvy) {
  for (size_t i = blockIdx.x * size_t(blockDim.x) + threadIdx.x; i < N; i += size_t(gridDim.x) * blockDim.x) {
    T lox = T(cxl + 0.5 * double(w[i])), hix = T(cxh - 0.5 * double(w[i]));
    T loy = T(cyl + 0.5 * double(h[i])), hiy = T(cyh - 0.5 * double(h[i]));
    T x = clampv(T(double(vx[i]) - alpha * double(gx[i])), lox, hix);
    T y = clampv(T(double(vy[i]) - alpha * double(gy[i])), loy, hiy);
    nux[i] = x;
    nuy[i] = y;
    nvx[i] = clampv(T(double(x) + coef * (double(x) - double(ux[i]))), lox, hix);
    nvy[i] = clampv(T(double(y) + coef * (double(y) - double(uy[i]))), loy, hiy);
  }
}

// first reference point: v - 0.044 bin * sign(g), clamped
template <class T>
__global__ void k_first(size_t N, const T* vx, const T* vy, const T* gx, const T* gy, const T* w, const T* h,
                        double bw, double bh, double cxl, double cxh, double cyl, double cyh, T* px, T* py) {
  for (size_t i = blockIdx.x * size_t(blockDim.x) + threadIdx.x; i < N; i += size_t(gridDim.x) * blockDim.x) {
    double sx = gx[i] > 0 ? 1 : (gx[i] < 0 ? -1 : 0), sy = gy[i] > 0 ? 1 : (gy[i] < 0 ? -1 : 0);
    T lox = T(cxl + 0.5 * double(w[i])), hix = T(cxh - 0.5 * double(w[i]));
    T loy = T(cyl + 0.5 * double(h[i])), hiy = T(cyh - 0.5 * double(h[i]));
    px[i] = clampv(T(double(vx[i]) - 0.044 * bw * sx), lox, hix);
    py[i] = clampv(T(double(vy[i]) - 0.044 * bh * sy), loy, hiy);
  }
}

// ---------------------------------------------------------------- the loop

template <class T>
struct Gemm;
template <>
struct Gemm<float> {
  static void rm(cublasHandle_t h, int M, const float* A, const float* B, float* C) {
    const float one = 1, zero = 0;  // row-major A B = column-major (B^T A^T)^T
    ckb(cublasSgemm(h, CUBLAS_OP_N, CUBLAS_OP_N, M, M, M, &one, B, M, A, M, &zero, C, M), "sgemm");
  }
};
template <>
struct Gemm<double> {
  static void rm(cublasHandle_t h, int M, const double* A, const double* B, double* C) {
    const double one = 1, zero = 0;
    ckb(cublasDgemm(h, CUBLAS_OP_N, CUBLAS_OP_N, M, M, M, &one, B, M, A, M, &zero, C, M), "dgemm");
  }
};

template <class T>
void run(const NesterovInput& in, NesterovOutput& out, bool profile) {
  using clk = std::chrono::steady_clock;
  const size_t N = in.N, nm = in.nm, nP = in.pvar.size();
  const int nnets = int(in.net_start.size()) - 1;
  const int warp_blocks = int((size_t(std::max(nnets, 0)) * 32 + kBlock - 1) / kBlock);
  const int M = in.M;
  const size_t MM = size_t(M) * M;
  const double ba = in.bw * in.bh;
  GridDev gd{M, in.gxl, in.gyl, in.bw, in.bh};

  cublasHandle_t hb;
  ckb(cublasCreate(&hb), "create");
  struct HandleGuard {
    cublasHandle_t h;
    ~HandleGuard() { cublasDestroy(h); }
  } guard{hb};

  DevBuf<T> w, h, sw, sh, scale, area, npins;
  w.upload(in.w);
  h.upload(in.h);
  sw.upload(in.sw);
  sh.upload(in.sh);
  scale.upload(in.scale);
  area.upload(in.area);
  npins.upload(in.npins);
  DevBuf<int> pvar, ns, np;
  pvar.upload(in.pvar);
  ns.upload(in.net_start);
  np.upload(in.net_pins);
  DevBuf<T> poffx, poffy, fixx, fixy, nw;
  poffx.upload(in.poffx);
  poffy.upload(in.poffy);
  fixx.upload(in.fixx);
  fixy.upload(in.fixy);
  std::vector<double> net_w = in.net_w;
  nw.upload(net_w);

  // DCT bases, row-major: C[u][b] = cos(pi u (2b+1) / 2M), CT = C^T, S, ST likewise
  std::vector<double> C(MM), CT(MM), S(MM), ST(MM);
  const double pi = 3.14159265358979323846;
  for (int u = 0; u < M; ++u)
    for (int b = 0; b < M; ++b) {
      double ang = pi * u * (2 * b + 1) / (2.0 * M);
      C[size_t(u) * M + b] = CT[size_t(b) * M + u] = std::cos(ang);
      S[size_t(u) * M + b] = ST[size_t(b) * M + u] = std::sin(ang);
    }
  DevBuf<T> dC, dCT, dS, dST, gfixed, mov, rho, t1, t2, ga, ex, ey, tmp;
  dC.upload(C);
  dCT.upload(CT);
  dS.upload(S);
  dST.upload(ST);
  gfixed.upload(in.fixed);
  for (auto* b : {&mov, &rho, &t1, &t2, &ga, &ex, &ey, &tmp}) b->alloc(MM);

  DevBuf<T> ux(N), uy(N), vx(N), vy(N), gvx(N), gvy(N), nux(N), nuy(N), nvx(N), nvy(N), gnx(N), gny(N);
  DevBuf<T> wgx(std::max<size_t>(nm, 1)), wgy(std::max<size_t>(nm, 1)), dgx(N), dgy(N);
  ux.upload(in.ux);
  uy.upload(in.uy);
  DevBuf<double> red(4);

  double t_wl = 0, t_den = 0, t_dct = 0;
  auto sync_time = [&](clk::time_point t0) {
    if (!profile) return 0.0;
    ck(cudaDeviceSynchronize(), "sync");
    return std::chrono::duration<double>(clk::now() - t0).count();
  };

  double gamma = 0, lambda = 0;
  auto set_gamma = [&](double tau) {
    double t = std::max(0.1, std::min(1.0, tau));
    gamma = 4.0 * 0.5 * (in.bw + in.bh) * std::pow(10.0, (t - 0.1) * 20.0 / 9.0 - 1.0);
  };
  auto reduce_get = [&](int k) {
    std::vector<double> r = red.download();
    return std::vector<double>(r.begin(), r.begin() + k);
  };

  auto wl_grad = [&](const T* X, const T* Y) {
    auto t0 = clk::now();
    wgx.zero();
    wgy.zero();
    if (nnets > 0)
      k_wl_grad<T><<<warp_blocks, kBlock>>>(nnets, ns.p, np.p, nw.p, pvar.p, X, Y, poffx.p, poffy.p, fixx.p, fixy.p,
                                            gamma, wgx.p, wgy.p);
    t_wl += sync_time(t0);
  };
  auto density_grad = [&](const T* X, const T* Y) {
    auto t0 = clk::now();
    mov.zero();
    k_deposit<T><<<blocks_for(N), kBlock>>>(gd, N, X, Y, sw.p, sh.p, scale.p, mov.p);
    k_rho<T><<<blocks_for(MM), kBlock>>>(MM, mov.p, gfixed.p, T(1.0 / ba), rho.p);
    t_den += sync_time(t0);
    t0 = clk::now();
    Gemm<T>::rm(hb, M, dC.p, rho.p, t1.p);
    Gemm<T>::rm(hb, M, t1.p, dCT.p, ga.p);
    k_spectral<T><<<blocks_for(MM), kBlock>>>(M, ga.p, in.W, in.H, t1.p, t2.p);
    Gemm<T>::rm(hb, M, dST.p, t1.p, tmp.p);
    Gemm<T>::rm(hb, M, tmp.p, dC.p, ex.p);
    Gemm<T>::rm(hb, M, dCT.p, t2.p, tmp.p);
    Gemm<T>::rm(hb, M, tmp.p, dS.p, ey.p);
    t_dct += sync_time(t0);
    t0 = clk::now();
    k_gather<T><<<blocks_for(N), kBlock>>>(gd, N, X, Y, sw.p, sh.p, scale.p, ex.p, ey.p, dgx.p, dgy.p);
    t_den += sync_time(t0);
  };
  auto grad = [&](const T* X, const T* Y, T* GX, T* GY) {
    wl_grad(X, Y);
    density_grad(X, Y);
    k_combine<T><<<blocks_for(N), kBlock>>>(N, nm, wgx.p, wgy.p, dgx.p, dgy.p, npins.p, area.p, gamma, lambda, GX, GY);
  };
  auto overflow_of = [&](const T* X, const T* Y) {
    auto t0 = clk::now();
    t1.zero();
    k_deposit<T><<<blocks_for(nm), kBlock>>>(gd, nm, X, Y, w.p, h.p, nullptr, t1.p);
    red.zero();
    k_overflow<T><<<blocks_for(MM), kBlock>>>(MM, t1.p, gfixed.p, ba * in.target, red.p);
    double over = reduce_get(1)[0];
    t_den += sync_time(t0);
    return over / in.mov_area;
  };
  auto hpwl_of = [&](const T* X, const T* Y) {
    red.zero();
    if (nnets > 0)
      k_hpwl<T><<<warp_blocks, kBlock>>>(nnets, ns.p, np.p, pvar.p, X, Y, poffx.p, poffy.p, fixx.p, fixy.p, red.p);
    return reduce_get(1)[0];
  };
  auto step_est = [&](const T* ax, const T* ay, const T* bx, const T* by, const T* gax, const T* gay, const T* gbx,
                      const T* gby) {
    red.zero();
    k_step<T><<<blocks_for(N), kBlock>>>(ax, ay, bx, by, gax, gay, gbx, gby, N, red.p);
    std::vector<double> r = reduce_get(2);
    return r[1] > 0 ? std::sqrt(r[0] / r[1]) : 0.0;
  };

  ck(cudaDeviceSynchronize(), "setup");
  auto t_start = clk::now();

  // initial lambda from the gradient magnitudes
  double tau = overflow_of(ux.p, uy.p);
  set_gamma(tau);
  wl_grad(ux.p, uy.p);
  density_grad(ux.p, uy.p);
  red.zero();
  if (nm) k_abssum<T><<<blocks_for(nm), kBlock>>>(wgx.p, wgy.p, nm, red.p);
  k_abssum<T><<<blocks_for(N), kBlock>>>(dgx.p, dgy.p, N, red.p + 1);
  std::vector<double> sums = reduce_get(2);
  lambda = sums[1] > 0 ? in.init_lambda_ratio * sums[0] / sums[1] : 1.0;

  ck(cudaMemcpy(vx.p, ux.p, N * sizeof(T), cudaMemcpyDeviceToDevice), "copy");
  ck(cudaMemcpy(vy.p, uy.p, N * sizeof(T), cudaMemcpyDeviceToDevice), "copy");
  grad(vx.p, vy.p, gvx.p, gvy.p);
  // previous reference point for the first step-length estimate (nux/nuy as scratch, gnx/gny its gradient)
  k_first<T><<<blocks_for(N), kBlock>>>(N, vx.p, vy.p, gvx.p, gvy.p, w.p, h.p, in.bw, in.bh, in.cxl, in.cxh, in.cyl,
                                        in.cyh, nux.p, nuy.p);
  grad(nux.p, nuy.p, gnx.p, gny.p);
  double alpha = step_est(vx.p, vy.p, nux.p, nuy.p, gvx.p, gvy.p, gnx.p, gny.p);
  if (!(alpha > 0)) alpha = 0.01 * in.bw;

  double ak = 1.0;
  double hp_prev = hpwl_of(ux.p, uy.p);
  double ref_delta = 0.003 * std::max(hp_prev, 1.0);
  std::vector<double> cps = in.checkpoints;
  std::sort(cps.rbegin(), cps.rend());
  size_t next_cp = 0;
  int it = 0;
  for (; it < in.max_iters; ++it) {
    double ak1 = (1 + std::sqrt(4 * ak * ak + 1)) / 2;
    double coef = (ak - 1) / ak1;
    double alpha_new = alpha;
    for (int bt = 0; bt < 10; ++bt) {
      k_nesterov<T><<<blocks_for(N), kBlock>>>(N, vx.p, vy.p, gvx.p, gvy.p, ux.p, uy.p, w.p, h.p, alpha, coef, in.cxl,
                                               in.cxh, in.cyl, in.cyh, nux.p, nuy.p, nvx.p, nvy.p);
      grad(nvx.p, nvy.p, gnx.p, gny.p);
      alpha_new = step_est(nvx.p, nvy.p, vx.p, vy.p, gnx.p, gny.p, gvx.p, gvy.p);
      if (alpha_new > 0.95 * alpha) break;
      alpha = alpha_new;
    }
    std::swap(ux.p, nux.p);
    std::swap(uy.p, nuy.p);
    std::swap(vx.p, nvx.p);
    std::swap(vy.p, nvy.p);
    std::swap(gvx.p, gnx.p);
    std::swap(gvy.p, gny.p);
    alpha = alpha_new;
    ak = ak1;

    tau = overflow_of(ux.p, uy.p);
    set_gamma(tau);
    double hp = hpwl_of(ux.p, uy.p);
    double p = (hp - hp_prev) / ref_delta;
    double mu = p < 0 ? 1.1 : std::max(0.95, std::pow(1.1, 1 - p));
    lambda *= mu;
    hp_prev = hp;
    if (in.verbose && (it % 50 == 0))
      std::printf("  iter %4d  overflow %.3f  hpwl %.5g um  lambda %.3g  gamma %.3g\n", it, tau, hp / in.dbu, lambda,
                  gamma);
    while (next_cp < cps.size() && tau < cps[next_cp]) {
      if (in.on_checkpoint) {
        std::vector<double> X = ux.download(), Y = uy.download();
        X.resize(nm);
        Y.resize(nm);
        in.on_checkpoint(X, Y, tau, net_w);
        nw.upload(net_w);
      }
      ++next_cp;
    }
    if (tau < in.stop_overflow) break;
    if (!std::isfinite(hp)) break;
  }
  ck(cudaDeviceSynchronize(), "loop");
  out.seconds = std::chrono::duration<double>(clk::now() - t_start).count();
  out.ux = ux.download();
  out.uy = uy.download();
  out.ux.resize(nm);
  out.uy.resize(nm);
  out.iters = it;
  out.overflow = tau;
  out.t_wl = t_wl;
  out.t_density = t_den;
  out.t_dct = t_dct;
  out.t_other = profile ? std::max(0.0, out.seconds - t_wl - t_den - t_dct) : 0;
}

}  // namespace

bool gpu_available(std::string* why) {
  int n = 0;
  cudaError_t e = cudaGetDeviceCount(&n);
  if (e != cudaSuccess || n == 0) {
    if (why) *why = e != cudaSuccess ? cudaGetErrorString(e) : "no CUDA device";
    return false;
  }
  return true;
}

void nesterov_gpu(const NesterovInput& in, NesterovOutput& out, bool profile) {
  cudaDeviceProp prop{};
  ck(cudaGetDeviceProperties(&prop, 0), "device");
  out.device = prop.name;
  if (in.fp64)
    run<double>(in, out, profile);
  else
    run<float>(in, out, profile);
}

}  // namespace pl
