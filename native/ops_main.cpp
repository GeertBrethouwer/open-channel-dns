// Tests of single terms of the native solver that the full-solution tests hardly see.
//   c++ -O3 -std=c++17 -DOCDNS_DOUBLE native/ops_main.cpp -o build/ocdns_ops && ./build/ocdns_ops
// 1. Explicit right-hand side (convection, x-z diffusion) of a smooth field against the exact derivatives: order 2.
// 2. Crank-Nicolson: decay of w = sin(pi y/2) alone (no convection, no pressure): order 2 in time.
// 3. A NaN or Inf at one point of u, v or w must be found by finite() and maxDiv().
#include <algorithm>
#include <atomic>
#include <cmath>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <limits>
#include <mutex>
#include <thread>
#include <vector>
#define private public
#include "ocdns.hpp"
#undef private
using namespace ocdns;

int main() {
  const double a = 2 * PI / 4, b = 2 * PI / 2;
  // value, d/dx, d/dy, d/dz, (dxx + dzz); v = 0 at y = 0 and 1, all of order one
  auto fu = [&](double x, double y, double z, double* r) {
    const double Y = std::sin(PI * y / 2), D = PI / 2 * std::cos(PI * y / 2), s = std::sin(a * x + b * z), c = std::cos(a * x + b * z);
    r[0] = Y * (1 + s); r[1] = Y * a * c; r[2] = D * (1 + s); r[3] = Y * b * c; r[4] = -Y * (a * a + b * b) * s; };
  auto fv = [&](double x, double y, double z, double* r) {
    const double Y = std::sin(PI * y), D = PI * std::cos(PI * y), s = std::sin(a * x - b * z), c = std::cos(a * x - b * z);
    r[0] = Y * (1 + 0.5 * s); r[1] = 0.5 * Y * a * c; r[2] = D * (1 + 0.5 * s); r[3] = -0.5 * Y * b * c; r[4] = -0.5 * Y * (a * a + b * b) * s; };
  auto fw = [&](double x, double y, double z, double* r) {
    const double Y = std::sin(PI * y / 2), D = PI / 2 * std::cos(PI * y / 2), s = std::cos(a * x + 0.3) * std::cos(b * z);
    r[0] = Y * s; r[1] = -Y * a * std::sin(a * x + 0.3) * std::cos(b * z); r[2] = D * s;
    r[3] = -Y * b * std::cos(a * x + 0.3) * std::sin(b * z); r[4] = -Y * (a * a + b * b) * s; };
  std::printf("-- explicit right-hand side, Re = 10, stretch 1.8 (max error Hu, Hv, Hw)\n");
  double prev[3] = {0, 0, 0};
  bool ok = true;
  for (int N : {16, 32, 64, 128}) {
    Params p; p.Re = 10; p.Nx = p.Ny = p.Nz = N; p.amp = 0; p.threads = 2;
    Solver s(p);
    auto each = [&](auto f) {
      for (int j = 0; j < N; ++j) for (int k = 0; k < N; ++k) for (int i = 0; i < N; ++i) {
        const size_t I = s.idx(i, j, k); const double hx = s.dx / 2, hz = s.dz / 2, x = i * s.dx, z = k * s.dz;
        f(0, I, x, s.yc[j], z + hz); if (j) f(1, I, x + hx, s.yf[j], z + hz); f(2, I, x + hx, s.yc[j], z); } };
    std::fill(s.v.begin(), s.v.end(), real(0));
    each([&](int q, size_t I, double x, double y, double z) {
      double r[5]; if (q == 0) { fu(x, y, z, r); s.u[I] = real(r[0]); } else if (q == 1) { fv(x, y, z, r); s.v[I] = real(r[0]); } else { fw(x, y, z, r); s.w[I] = real(r[0]); } });
    s.computeRHS();
    double e[3] = {0, 0, 0};
    each([&](int q, size_t I, double x, double y, double z) {
      double U[5], V[5], W[5]; fu(x, y, z, U); fv(x, y, z, V); fw(x, y, z, W);
      const double* c = q == 0 ? U : (q == 1 ? V : W);
      const double H = -(U[0] * c[1] + V[0] * c[2] + W[0] * c[3] + c[0] * (U[1] + V[2] + W[3])) + s.nu * c[4];
      e[q] = std::max(e[q], std::fabs(H - (q == 0 ? s.Hu : (q == 1 ? s.Hv : s.Hw))[I])); });
    std::printf("N = %3d   %.2e  %.2e  %.2e", N, e[0], e[1], e[2]);
    if (prev[0] > 0) { std::printf("   orders"); for (int q = 0; q < 3; ++q) { const double o = std::log2(prev[q] / e[q]); std::printf(" %.2f", o); if (N == 128 && o < 1.8) ok = false; } }
    std::printf("\n"); std::copy(e, e + 3, prev);
  }
  std::printf("-- decay of w = sin(pi y/2), Re = 1, Ny = 32, T = 0.4, against the smallest dt\n");
  for (int rk : {3, 4}) {
    double pe = 0;
    std::vector<double> ref;
    for (double dt : {0.0003125, 0.04, 0.02, 0.01, 0.005}) {
      Params p; p.Re = 1; p.Nx = p.Nz = 4; p.Ny = 32; p.amp = 0; p.laminar = true; p.rk = rk; p.threads = 1;
      Solver s(p);
      std::vector<double> u, v, w; s.getState(u, v, w);
      for (int j = 0; j < 32; ++j) for (int m = 0; m < s.n; ++m) w[size_t(s.n) * j + m] = std::sin(PI * s.yc[j] / 2);
      s.setState(u, v, w, 0);
      for (long q = std::lround(0.4 / dt); q > 0; --q) s.step(dt);
      s.getState(u, v, w);
      if (ref.empty()) { ref = w; std::printf("rk = %d  smallest dt: decay factor %.6f, exact %.6f\n", rk, w[size_t(s.n) * 31] / std::sin(PI * s.yc[31] / 2), std::exp(-PI * PI / 4 * 0.4)); continue; }
      double e = 0; for (size_t I = 0; I < w.size(); ++I) e = std::max(e, std::fabs(w[I] - ref[I]));
      std::printf("   dt %.4f  %.2e", dt, e);
      if (pe > 0) { const double o = std::log2(pe / e); std::printf("  order %.2f", o); if (dt < 0.006 && o < 1.8) ok = false; }
      std::printf("\n"); pe = e;
    }
  }
  std::printf("-- NaN or Inf at one point: finite(), maxDiv()\n");
  {
    Params p; p.Nx = p.Ny = p.Nz = 16; p.threads = 1;
    Solver s(p);
    bool good = s.finite() && s.maxDiv() < 1e-3;
    for (std::vector<real>* f : {&s.u, &s.v, &s.w})
      for (real bad : {std::numeric_limits<real>::quiet_NaN(), std::numeric_limits<real>::infinity(), -std::numeric_limits<real>::infinity()}) {
        real& x = (*f)[s.idx(5, 9, 7)];
        const real old = x;
        x = bad;
        good = good && !s.finite() && std::isinf(s.maxDiv());
        x = old;
      }
    good = good && s.finite() && s.maxDiv() < 1e-3;
    std::printf("%s\n", good ? "found" : "NOT FOUND");
    ok = ok && good;
  }
  std::printf("%s\n", ok ? "PASS" : "FAIL");
  return ok ? 0 : 1;
}
