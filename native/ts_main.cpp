// Tollmien-Schlichting wave test of the native solver against linear stability theory.
//   c++ -O3 -std=c++17 -DOCDNS_DOUBLE native/ts_main.cpp -o build/ocdns_ts
// Usage: ocdns_ts [space|time|all] [threads] [mode name|all] [modes file]
// Reference waves: test/ts_modes.py (Orr-Sommerfeld/Squire), written to test/ts_modes.txt.
//
// A small wave is added to the base flow and advanced with the full nonlinear solver. Reported:
// growth rate w_i and phase speed c from the Fourier amplitude of the wave, and the rms difference between
// the computed and the exact wave at the end, relative to the exact wave.
// Exit status 1 if a limit is exceeded (lines "FAIL"): on 64x128 the errors of w_i, c and the wave (single
// precision: only for CFL > 1), and in double precision the ratio of the wave errors in the grid
// refinement. Runs above the stability limit are expected to blow up.
#include <algorithm>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>

#include "ocdns.hpp"

using namespace ocdns;
using cplx = std::complex<double>;

namespace {

struct Mode {
  std::string name;
  int n = 0;
  double Re, a, b, wr, wi;
  std::vector<cplx> c[5];  // Chebyshev coefficients of U, U'', u, v, w
  cplx eval(int q, double y) const {
    const double x = 2 * y - 1;
    cplx b1 = 0, b2 = 0;
    for (int j = n - 1; j > 0; --j) { const cplx t = 2 * x * b1 - b2 + c[q][j]; b2 = b1; b1 = t; }
    return x * b1 - b2 + c[q][0];
  }
};

std::vector<Mode> load(const std::string& path) {
  std::ifstream f(path);
  std::vector<Mode> out;
  Mode m;
  while (f >> m.name >> m.n >> m.Re >> m.a >> m.b >> m.wr >> m.wi) {
    for (auto& q : m.c) q.assign(m.n, 0);
    for (int j = 0; j < m.n; ++j) {
      double r[8];
      for (double& x : r) f >> x;
      m.c[0][j] = r[0]; m.c[1][j] = r[1];
      for (int q = 0; q < 3; ++q) m.c[2 + q][j] = cplx(r[2 + 2 * q], r[3 + 2 * q]);
    }
    out.push_back(m);
  }
  return out;
}

struct Result { double wi, c, err, div, cfl, cfl0; };  // cfl: largest, cfl0: first step

Result run(const Mode& m, int Nx, int Ny, int Nz, double dt, double T, double eps, int rk, int threads) {
  Params p;
  p.Re = m.Re; p.Lx = 2 * PI / m.a; p.Lz = m.b > 0 ? 2 * PI / m.b : 1;
  p.Nx = Nx; p.Ny = Ny; p.Nz = m.b > 0 ? Nz : 1; p.stretch = 1.8; p.amp = 0; p.rk = rk; p.threads = threads;
  Solver s(p);
  const int n = s.n; Nz = s.Nz;
  const size_t N3 = size_t(n) * Ny;
  std::vector<double> u(N3), w(N3), v(N3 + n, 0.0);
  std::vector<cplx> hu(Ny), hv(Ny + 1), hw(Ny);
  std::vector<double> Uc(Ny), F(Ny);
  for (int j = 0; j < Ny; ++j) {
    Uc[j] = m.eval(0, s.yc[j]).real(); F[j] = -s.nu * m.eval(1, s.yc[j]).real();
    hu[j] = m.eval(2, s.yc[j]); hv[j] = j ? m.eval(3, s.yf[j]) : 0; hw[j] = m.eval(4, s.yc[j]);
  }
  auto ph = [&](double x, double z) { return std::polar(1.0, m.a * x + m.b * z); };
  // wave (complex factor A) at the staggered points; f(component, index, value)
  auto wave = [&](cplx A, auto f) {
    for (int k = 0; k < Nz; ++k)
      for (int i = 0; i < Nx; ++i) {
        const double x = i * s.dx, z = k * s.dz, hx = 0.5 * s.dx, hz = 0.5 * s.dz;
        const cplx pu = A * ph(x, z + hz), pv = A * ph(x + hx, z + hz), pw = A * ph(x + hx, z);
        for (int j = 0; j < Ny; ++j) {
          const size_t I = size_t(i) + size_t(Nx) * k + size_t(n) * j;
          f(0, j, I, (hu[j] * pu).real()); f(1, j, I, (hv[j] * pv).real()); f(2, j, I, (hw[j] * pw).real());
        }
      }
  };
  wave(eps, [&](int q, int j, size_t I, double a) {
    if (q == 0) u[I] = Uc[j] + a; else (q == 1 ? v : w)[I] = a;
  });
  // The body force -nu U'' holds the base flow (for the laminar profile it equals the pressure gradient).
  s.forcing = [&](double, real* Hu, real*, real*) {
    for (int j = 0; j < Ny; ++j) for (int q = 0; q < n; ++q) Hu[size_t(n) * j + q] += real(F[j]);
  };
  s.setState(u, v, w, 0);
  // energy inner product of the field with the eigenfunction
  auto amplitude = [&]() {
    s.getState(u, v, w);
    cplx A = 0; double N = 0;
    for (int j = 0; j < Ny; ++j) {
      cplx a[3] = {0, 0, 0};
      for (int k = 0; k < Nz; ++k)
        for (int i = 0; i < Nx; ++i) {
          const size_t I = size_t(i) + size_t(Nx) * k + size_t(n) * j;
          const double x = i * s.dx, z = k * s.dz, hx = 0.5 * s.dx, hz = 0.5 * s.dz;
          a[0] += u[I] * std::conj(ph(x, z + hz)); a[1] += v[I] * std::conj(ph(x + hx, z + hz)); a[2] += w[I] * std::conj(ph(x + hx, z));
        }
      A += s.dyc[j] * (std::conj(hu[j]) * a[0] + std::conj(hw[j]) * a[2]) + s.dyf[j] * std::conj(hv[j]) * a[1];
      N += s.dyc[j] * (std::norm(hu[j]) + std::norm(hw[j])) + s.dyf[j] * std::norm(hv[j]);
    }
    return A * (2.0 / (n * N));
  };
  Result r;
  const cplx A0 = amplitude();
  const long nst = std::lround(T / dt);
  double phase = 0; cplx last = A0;
  r.cfl = s.cmax * dt;
  for (long q = 1; q <= nst; ++q) {
    s.step(dt);
    r.cfl = std::max(r.cfl, s.cmax * dt);
    if (q == 1) r.cfl0 = s.cmax * dt;
    if (q % std::max(1L, std::lround(T / 40 / dt)) == 0 || q == nst) { const cplx A = amplitude(); phase += std::arg(A / last); last = A; }
  }
  r.wi = std::log(std::abs(last / A0)) / s.t;
  r.c = -phase / s.t / m.a;
  std::vector<double> mean(Ny, 0.0);
  for (int j = 0; j < Ny; ++j) { for (int q = 0; q < n; ++q) mean[j] += u[size_t(n) * j + q]; mean[j] /= n; }
  double e2 = 0, n2 = 0;
  wave(eps * std::exp(cplx(m.wi, -m.wr) * s.t), [&](int q, int j, size_t I, double a) {
    const double g = q == 1 ? s.dyf[j] : s.dyc[j];
    const double d = (q == 0 ? u[I] - mean[j] : (q == 1 ? v[I] : w[I])) - a;
    e2 += g * d * d; n2 += g * a * a;
  });
  r.err = std::sqrt(e2 / n2); r.div = s.maxDiv();
  return r;
}

void row(const char* head, const Mode& m, const Result& r, double& prev) {
  std::printf("%s w_i %+.5f (%+5.2f%%)  c %.5f (%+5.2f%%)  wave error %.2e", head, r.wi, 100 * (r.wi / m.wi - 1),
              r.c, 100 * (r.c * m.a / m.wr - 1), r.err);
  if (prev > 0) std::printf("  ratio %.2f", prev / r.err);
  std::printf("  CFL %.2f  div %.0e\n", r.cfl, r.div);
  std::fflush(stdout);
  prev = r.err;
}

int failed = 0;
void check(bool ok, const char* what) {
  if (!ok) { std::printf("FAIL: %s\n", what); ++failed; }
}
constexpr bool DBL = sizeof(real) == 8;
// run on 64x128. In single precision the accuracy is checked for CFL > 1 only: at smaller time steps the increments
// approach the rounding error of the velocity and the growth rate scatters (README.md).
void checkFine(const Mode& m, const Result& r) {
  check(std::isfinite(r.wi + r.c + r.err), "NaN or Inf");
  check(r.div < (DBL ? 1e-11 : 1e-4), "divergence");
  if (!DBL && r.cfl0 < 1) return;
  check(std::fabs(r.wi - m.wi) < 4e-4, "growth rate");
  check(std::fabs(r.c * m.a / m.wr - 1) < 0.004, "phase speed");
  check(r.err < 0.035, "wave error");
}

}  // namespace

int main(int argc, char** argv) {
  const std::string which = argc > 1 ? argv[1] : "all";
  const int threads = argc > 2 ? std::atoi(argv[2]) : 4;
  const auto modes = load(argc > 4 ? argv[4] : "test/ts_modes.txt");
  if (modes.empty()) { std::printf("no modes file\n"); return 1; }
  const std::string only = argc > 3 ? argv[3] : "all";
  const double eps = DBL ? 1e-6 : 1e-3, T = 15;
  std::printf("precision: %s, wave amplitude %.0e, T = %g, stretch 1.8\n", DBL ? "double" : "single (float)", eps, T);
  char h[80];
  int runs = 0;
  for (const Mode& m : modes) {
    if (only != "all" && only != m.name) continue;
    std::printf("== %s: Re_b %.1f, a %.4f, b %.4f; theory w_i %+.5f, c %.5f\n", m.name.c_str(), m.Re, m.a, m.b, m.wi, m.wr / m.a);
    if (which != "time") {
      double prev = 0;
      std::printf("-- grid refinement, dt ~ dx^2\n");
      for (int N : {16, 32, 64}) {
        const double dt = 0.04 * 256 / (N * N);
        std::snprintf(h, sizeof h, "%3dx%3dx%2d dt %.5f ", N, 2 * N, m.b > 0 ? N : 1, dt);
        const Result r = run(m, N, 2 * N, N, dt, T, eps, 4, threads);
        const double before = prev;
        row(h, m, r, prev);
        if (DBL && N > 16) check(before / r.err > 3.7, "order in space");
        if (N == 64) checkFine(m, r);
        ++runs;
      }
    }
    if (which != "space" && m.b == 0) {
      for (int rk : {3, 4}) {
        std::printf("-- time refinement on 64x128, rk = %d\n", rk);
        double prev = 0;
        for (double dt : {0.15, 0.1, 0.05, 0.025, 0.0125, 0.00625, 0.003125}) {
          std::snprintf(h, sizeof h, "dt %.6f ", dt);
          const Result r = run(m, 64, 128, 1, dt, T, eps, rk, threads);
          row(h, m, r, prev);
          if (r.cfl0 < (rk == 3 ? 1.73 : 2.83)) checkFine(m, r);
          else std::printf("   (CFL %.2f in the first step: above the stability limit)\n", r.cfl0);
          if (!std::isfinite(prev)) prev = 0;
          ++runs;
        }
      }
    }
  }
  check(runs > 0, "no run for these arguments");
  std::printf("%s\n", failed ? "FAIL" : "PASS");
  return failed ? 1 : 0;
}
