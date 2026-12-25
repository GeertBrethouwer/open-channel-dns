"""Reference Tollmien-Schlichting waves for native/ts_main.cpp and test/ts.js (needs numpy and scipy).

Solves the Orr-Sommerfeld and Squire equations by Chebyshev collocation on 0 < y < 1 with the
boundary conditions of the DNS: v = v' = eta = 0 at the wall, v = v'' = eta' = 0 at the free-slip
surface. Perturbations are q(y) exp(i(a x + b z - w t)), in units of h and U_b.

Base flows:
  laminar  U = 1.5 (2y - y^2). The modes are those of plane Poiseuille flow with v odd about the
           centreline. The famous unstable TS mode has v even, so it cannot exist here: all waves decay.
  blasius  Blasius profile, displacement thickness 0.15, bulk velocity 1, held steady by the body
           force -nu U''. Its TS wave grows; blasius-oblique-growing is an oblique wave that grows.
Writes test/ts_modes.txt: Chebyshev coefficients of U, U'' and u, v, w (argument 2y - 1).
"""
import os
import numpy as np
from numpy.polynomial import chebyshev as C
from scipy.integrate import solve_ivp
from scipy.linalg import eig


def cheb(N):
    x = np.cos(np.pi * np.arange(N + 1) / N)
    c = np.r_[2, np.ones(N - 1), 2] * (-1.0) ** np.arange(N + 1)
    X = np.tile(x[:, None], (1, N + 1))
    D = np.outer(c, 1 / c) / (X - X.T + np.eye(N + 1))
    return D - np.diag(D.sum(1)), x


def solve_os(y, D, U, dU, ddU, nu, a, b, top, target=None):
    """Eigenvalues w (sorted by growth), or the mode nearest target. top: 'slip' or 'wall'."""
    n = len(y); I = np.eye(n); D2 = D @ D; k2 = a * a + b * b
    L = D2 - k2 * I
    A = -1j * a * (U[:, None] * L - np.diag(ddU)) + nu * (L @ L)
    B = L.astype(complex)
    # rows 0, 1: upper boundary (y[0]); rows -1, -2: wall
    for r, row in ((0, I[0]), (1, D2[0] if top == "slip" else D[0]), (-1, I[-1]), (-2, D[-1])):
        A[r] = row; B[r] = 0
    s, V = eig(A, B)
    ok = np.isfinite(s) & (abs(s) < 1e3)
    w, V = 1j * s[ok], V[:, ok]
    if target is None:
        return w[np.argsort(-w.imag)]
    q = np.argmin(abs(w - target)); w, v = w[q], V[:, q]
    S = -1j * w * I - (-1j * a * np.diag(U) + nu * L)
    rhs = -1j * b * dU * v
    S[0] = D[0]; S[-1] = I[-1]; rhs[0] = rhs[-1] = 0
    eta = np.linalg.solve(S, rhs)
    dv = D @ v
    q = np.array([1j * (a * dv - b * eta) / k2, v, 1j * (b * dv + a * eta) / k2])
    return w, q / q.flat[np.argmax(abs(q))]


def blasius(y, dstar=0.15):
    f = lambda t, s: [s[1], s[2], -0.5 * s[0] * s[2]]
    e = y * 1.7207876573 / dstar
    s = solve_ivp(f, (0, e.max()), [0, 0, 0.33205733621519630], t_eval=np.sort(e), rtol=1e-13, atol=1e-14, method="DOP853").y
    s = s[:, np.argsort(np.argsort(e))]
    g = 1.7207876573 / dstar
    Uinf = g / s[0][np.argmax(y)]                      # bulk velocity 1
    return Uinf * s[1], Uinf * g * s[2], -0.5 * Uinf * g * g * s[0] * s[2], Uinf


def coef(x, f):
    return C.chebfit(x, f.real, len(x) - 1) + 1j * C.chebfit(x, f.imag, len(x) - 1)


def main():
    # --- checks of this eigenvalue solver against published values
    D, x = cheb(100)
    one = np.ones_like(x)
    w = solve_os(x, D, 1 - x * x, -2 * x, -2 * one, 1e-4, 1.0, 0, "wall")
    print("Orszag (1971), Re 10000, a 1: c = %.8f %+.8fi   (published 0.23752649 +0.00373967i)" % (w[0].real, w[0].imag))

    out = []
    def case(name, base, Re, a, b, pick):
        res = []
        for N in (90, 120):
            D, x = cheb(N); D = 2 * D; y = (x + 1) / 2
            if base == "laminar":
                U, dU, ddU = 1.5 * (2 * y - y * y), 3 - 3 * y, -3 + 0 * y
            else:
                U, dU, ddU, _ = blasius(y)
            ws = solve_os(y, D, U, dU, ddU, 1 / Re, a, b, "slip")
            w, q = solve_os(y, D, U, dU, ddU, 1 / Re, a, b, "slip", pick(ws))
            res.append(w)
        c = [coef(x, f) for f in (U, ddU, *q)]
        print("%-23s Re %8.2f a %.4f b %.4f  w = %.8f %+.8fi  c = %.6f  (change N 90 -> 120: %.0e); least stable w_i %+.5f"
              % (name, Re, a, b, w.real, w.imag, w.real / a, abs(res[1] - res[0]), ws[0].imag))
        out.append("%s %d %.12f %.15g %.15g %.15g %.15g" % (name, len(x), Re, a, b, w.real, w.imag))
        for j in range(len(x)):
            out.append(" ".join("%.17g" % t for t in (c[0][j].real, c[1][j].real, c[2][j].real, c[2][j].imag,
                                                       c[3][j].real, c[3][j].imag, c[4][j].real, c[4][j].imag)))

    # wall mode: least stable one travelling slower than half the surface velocity
    wall = lambda a: (lambda ws: next(w for w in ws if 0.05 < w.real / a < 0.75))
    case("laminar-2d", "laminar", 20000 / 3, 1.0, 0.0, wall(1.0))
    case("laminar-oblique", "laminar", 20000 / 3, 1.0, 1.0, wall(1.0))
    Uinf = 1 / 0.85
    a = 0.308 / 0.15; Re = 998 / (0.15 * Uinf)
    case("blasius-2d", "blasius", Re, a, 0.0, lambda ws: ws[0])
    case("blasius-oblique", "blasius", Re, a, a / 2, lambda ws: ws[0])
    # the growing 2D wave turned by 30 degrees (Squire): same wavenumber and a Re, so w_i is cos(30) times that of blasius-2d
    c30 = np.cos(np.pi / 6)
    case("blasius-oblique-growing", "blasius", Re / c30, a * c30, a / 2, lambda ws: ws[0])
    open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ts_modes.txt"), "w").write("\n".join(out) + "\n")


main()
