# Open Channel DNS

An interactive direct numerical simulation (DNS) of turbulent open channel flow that runs in the browser, on phones as well as desktops. No installation or server-side code is needed.

- **Geometry:** periodic in x (streamwise) and z (spanwise), with a no-slip wall at y = 0 and a free-slip, rigid-lid surface at y = h.
- **Forcing:** constant streamwise mass flux. A uniform streamwise pressure gradient holds U_b = 1; there is no mean spanwise pressure gradient.
- **Settings:** bulk Reynolds number Re_b = U_b h / ν, domain lengths L_x and L_z, and grid sizes N_x, N_y, N_z. Wall stretching, CFL number and the initial disturbances can also be set.
- **Output:** live x–z, x–y and z–y slices of u, u′, v, w and the fluctuating spanwise vorticity ω_z′; mean velocity and Reynolds-stress profiles in wall units, with the total shear stress (viscous plus Reynolds) and its converged value 1 − y⁺/Re_τ; and time histories of Re_τ and the fluctuation energy.

## Numerics

- **Discretisation:** second-order central finite differences on a staggered (MAC) grid, with the convective terms in divergence form. The grid is uniform in x and z and clustered towards the wall in y with a tanh mapping.
- **Time integration:** low-storage third-order Runge–Kutta for convection and the x–z viscous terms, with Crank–Nicolson for the wall-normal viscous term. The default is the four-stage scheme of the SIMSON user guide (Table 5.1) with CFL = 2.5; option `rk: 3` (C++: `Params::rk = 3`) selects the three-stage scheme of Wray. The CFL number is |u|/Δx + |v|/Δy + |w|/Δz.
- **Pressure:** a pressure-correction projection at every stage, as in [CaNS](https://github.com/CaNS-World/CaNS): the old pressure gradient (fluctuating and mean) is in the predictor, the Poisson equation gives the correction φ, and p is updated with φ − ½ν α Δt ∂²φ/∂y², where the last term accounts for the implicit wall-normal diffusion. This makes the velocity second order in time. The Poisson equation is solved exactly with FFTs in x and z (modified wavenumbers) and a tridiagonal solve in y, which keeps the discrete divergence at round-off level. The FFT is radix-2 for powers of two and a self-sorting mixed-radix (Stockham) transform for N = 2^a 3^b 5^c; other sizes fall back to a plain DFT.
- **Initial condition:** a turbulent (1/7 power law) or laminar mean profile, plus large-scale divergence-free modes and weak noise.

The default case is Re_b = 3200 (Re_τ ≈ 200) in a 4h × 2h box on a 64 × 64 × 64 grid (Δx⁺ ≈ 13, Δz⁺ ≈ 6). The resolution is coarse for a second-order scheme, so treat the statistics as indicative. Smaller grids run much faster, especially in the browser.

## Two solvers, one page

| | Website | Android app |
|---|---|---|
| Solver | `src/solver.js`, JavaScript | `native/ocdns.hpp`, C++17 |
| Precision | double | single (`float` fields; sums and statistics in double). Compile with `-DOCDNS_DOUBLE` for double. |
| Threads | 1 | 4 by default, up to the number of cores (setting in the app); work is shared dynamically, so fast and slow phone cores both contribute |
| Runs | in the page's animation loop | on its own thread; the page fetches slices and statistics |

Both solvers implement the same algorithm and start from the same random field. In double precision they agree to at least 10 digits after 20 time steps. The page (`src/app.html`) talks to whichever solver is present: inside the Android app the WebView provides `window.OCDNSNative`, otherwise the JavaScript solver is used. The engine chip in the header shows which one runs.

## Files

| Path | Purpose |
|---|---|
| `src/solver.js` | The DNS solver (no dependencies) |
| `src/app.html` | Page layout, controls, rendering and plots |
| `build.py` | Inlines the solver into the page and writes the outputs below |
| `docs/index.html` | Standalone page served by GitHub Pages |
| `open-channel-dns.html` | Same page without the document skeleton, for publishing as a Claude artifact |
| `test/test.html` | Browser test harness for the solver (divergence, mass flux, timing) |
| `test/run.js` | The same checks for Node.js |
| `native/ocdns.hpp` | C++ port of the solver (header only, multithreaded) |
| `native/test_main.cpp` | Desktop test for the C++ solver (FFT accuracy, divergence, timing) |
| `test/mms.js`, `native/mms_main.cpp` | Manufactured-solution tests of the two solvers (see below) |
| `test/ts.js`, `native/ts_main.cpp` | Tollmien–Schlichting wave tests of the two solvers (see below) |
| `native/ops_main.cpp` | Tests of single terms of the C++ solver |
| `test/ts_modes.py`, `test/ts_modes.txt` | Reference waves from linear stability theory (needs numpy and scipy to regenerate) |
| `android/` | Android app: WebView with the page, JNI bridge (`app/src/main/cpp/ocdns_jni.cpp`) to the C++ solver |
| `android/app/src/main/assets/index.html` | The page as used inside the app (written by `build.py`) |

## Building

The page shows the version number `versionName` from `android/app/build.gradle.kts`; run `build.py` after changing it.

```bash
python3 build.py
```

To try it locally, serve the folder and open `http://localhost:8000/docs/`:

```bash
python3 -m http.server 8000
```

## C++ solver on the desktop

```bash
mkdir -p build && c++ -O3 -std=c++17 native/test_main.cpp -o build/ocdns_test
```
```bash
./build/ocdns_test 4 100
```

The arguments are the number of threads and the end time; optional Nx Ny Nz follow.

## Verification with a manufactured solution

`test/mms.js` and `native/mms_main.cpp` run both solvers with the same exact solution: three-dimensional, time
dependent and divergence free, with u = v = w = 0 at the wall and v = ∂u/∂y = ∂w/∂y = 0 at the surface (an x–y and
a z–y stream-function mode, an oblique x–z mode, the laminar mean profile and a time-dependent mean spanwise flow).
The body force F = ∂u/∂t + (u·∇)u − ν∇²u is added at every Runge–Kutta stage time through the solver's `forcing`
hook. The exact pressure is zero, so the projection and the flux correction have to remove what F contributes.

```bash
c++ -O3 -std=c++17 -DOCDNS_DOUBLE native/mms_main.cpp -o build/ocdns_mms && ./build/ocdns_mms all 4 1000
```
```bash
node test/mms.js all
```

(Without Node.js: `/System/Library/Frameworks/JavaScriptCore.framework/Versions/Current/Helpers/jsc src/solver.js test/mms.js -- all`.)

The MMS and TS programs check their results: orders of accuracy, errors on the finest grid, divergence and finite values. A line
`FAIL` names each limit that is exceeded, the last line is `PASS` or `FAIL`, and the exit status is 1 after a failure. In
single precision (C++) orders in time are not checked and the accuracy of the waves only for CFL above 1, because rounding
errors dominate at small time steps.

Results (Re = 100 for the grid refinement, Re = 1000 for the time refinement; largest error of u, v, w):

| N³ (dt = 10⁻³, t = 0.5) | 8 | 16 | 32 | 64 |
|---|---|---|---|---|
| error | 0.95 | 0.21 | 0.045 | 0.011 |

| dt (16³, t = 1, against dt = 1/2560, pressure-correction scheme) | 0.04 | 0.02 | 0.01 | 0.005 | 0.0025 |
|---|---|---|---|---|---|
| 3 stages | 5.6e-4 | 6.6e-5 | 8.5e-6 | 1.1e-6 | 1.4e-7 |
| 4 stages | 4.2e-5 | 3.1e-6 | 3.3e-7 | 5.7e-8 | 1.3e-8 |

- Second order in space; the discrete divergence stays at round-off. The two solvers (C++ in double precision)
  give the same errors to all printed digits, and both RK variants give the same spatial errors.
- In time, the third-order Runge–Kutta error dominates here because the exact pressure is zero; the four-stage scheme
  tends to second order at small dt. At large dt it is 13 times more accurate than the three-stage scheme.
- Versions up to 1.3 left the pressure gradient out of the predictor. That gave a wall slip and first order in time.

**Stability**: with the pressure-correction scheme the default case (C++, single precision) runs at the default CFL 2.5
(64³ to t = 80, mean Re_τ = 199.5) and on 32³ at CFL 2.5, 2.8 and 3.5 to t = 100. The following was measured with the scheme
of version 1.3 (Re_b = 3200, 64³, t = 40–150): both schemes run at CFL 2.0, and the four-stage scheme at the default CFL 2.5.
Above CFL ≈ 3.0 (three stages) or ≈ 3.8 (four stages) Δt stops growing because grid-scale noise raises the maximum
velocity. The three-stage scheme blows up at CFL 5, the four-stage scheme at 8.5. A four-stage step costs about
1.4 times a three-stage step.

### Manufactured solution with pressure

The solution above has zero pressure. `ocdns_mms pressure` adds p = A(t)(1 + sin 2y) cos(ax + bz), whose gradient is
non-zero at both boundaries, and uses unequal grid sizes that are not powers of two (Re = 100, Δt ~ Δx², t = 0.48).
Largest errors, C++ in double precision:

| grid | u | v | w | p |
|---|---|---|---|---|
| 24 × 30 × 20 | 1.2e-1 | 9.0e-3 | 3.7e-2 | 8.8e-3 |
| 48 × 60 × 40 | 2.8e-2 | 2.5e-3 | 8.2e-3 | 2.3e-3 |
| order | 2.16 | 1.88 | 2.18 | 1.96 |

The pressure is known up to one constant, so only its volume mean is removed before the comparison.

`ocdns_mms ptime` repeats the time refinement with this pressure (Re = 1000, 16³, four stages, largest error of u, v, w):

| dt | 0.04 | 0.02 | 0.01 | 0.005 | 0.0025 |
|---|---|---|---|---|---|
| pressure correction | 1.4e-4 | 3.5e-5 | 8.7e-6 | 2.2e-6 | 5.0e-7 |
| version 1.3 | 6.9e-3 | 3.4e-3 | 1.7e-3 | 8.1e-4 | 3.7e-4 |

The order is 2.0 (1.0 in version 1.3), and at dt = 0.04 the error is 50 times smaller.

### Single terms

`native/ops_main.cpp` checks that a NaN or Inf at a single point is found (`finite()`, `maxDiv()`), and two parts that the full solutions hardly test: the explicit right-hand side (convection
and x–z diffusion) for a smooth field of order one, and the Crank–Nicolson step for pure wall-normal diffusion. Both are
second order (Hu, Hv, Hw: 2.00, 2.00, 1.99 between 64³ and 128³; diffusion: 2.00 in time). As a check of the tests
themselves, five errors were put into copies of the solver (Crank–Nicolson weight, wall ghost value, grid spacing in the v
convection, z wavenumber, Runge–Kutta coefficient); each made at least one test fail.

```bash
c++ -O3 -std=c++17 -DOCDNS_DOUBLE native/ops_main.cpp -o build/ocdns_ops && ./build/ocdns_ops
```

## Verification with Tollmien–Schlichting waves

A small wave from linear stability theory is added to the base flow and advanced with the full nonlinear solver to
t = 15; its growth rate ω_i and phase speed c are compared with theory. The reference (Orr–Sommerfeld and Squire
equations, Chebyshev collocation) reproduces Orszag's c = 0.23752649 + 0.00373967i for plane Poiseuille flow.

```bash
c++ -O3 -std=c++17 -DOCDNS_DOUBLE native/ts_main.cpp -o build/ocdns_ts && ./build/ocdns_ts all 4
```
```bash
node test/ts.js
```

The unstable TS wave of plane Poiseuille flow has v even about the centreline. The free-slip surface requires v = 0
there, so it cannot occur in this flow and all waves on the laminar profile decay. A growing wave is tested on a Blasius
profile (displacement thickness 0.15), which a body force holds steady.

Error of ω_i, error of c, and rms error of the whole wave (C++ in double precision, Δt ~ Δx², γ = 1.8):

| wave | theory ω_i, c | 16 × 32 | 32 × 64 | 64 × 128 | wave-error ratios |
|---|---|---|---|---|---|
| laminar, 2D (Re_b 6667) | −0.07635, 0.4158 | −1.6 %, −2.7 %, 0.17 | −0.4 %, −0.7 %, 0.043 | −0.1 %, −0.2 %, 0.011 | 4.00, 4.00 |
| laminar, oblique | −0.08155, 0.4145 | −2.4 %, −2.6 %, 0.17 | −0.6 %, −0.7 %, 0.042 | −0.1 %, −0.2 %, 0.010 | 4.01, 4.00 |
| Blasius, 2D (growing) | +0.00998, 0.4387 | −40 %, −3.3 %, 0.44 | −10 %, −0.8 %, 0.11 | −3 %, −0.2 %, 0.029 | 3.84, 3.96 |
| Blasius, oblique | −0.00334, 0.4498 | +92 %, −3.2 %, 0.44 | +23 %, −0.8 %, 0.11 | +6 %, −0.2 %, 0.029 | 3.86, 3.97 |
| Blasius, oblique (growing, Re_b 6530) | +0.00865, 0.4387 | −36 %, −3.2 %, 0.37 | −9 %, −0.8 %, 0.096 | −2 %, −0.2 %, 0.024 | 3.86, 3.97 |

Grids are N_x × N_y; the oblique waves use N_z = N_x.

- Second order in space for all waves. The JavaScript solver gives the same errors for the two-dimensional waves.
- The results hardly depend on the time step: on 64 × 128 the growth rate changes by less than 0.2 % of its value between
  CFL 0.08 and 2.5 (in version 1.3 by 9 % for the Blasius wave).
- The growth rate needs a fine grid because it is a small difference of large terms.
- Linear stability limits for pure convection: CFL 1.73 with three stages and 2.83 with four. The runs agree: three
  stages are stable at 1.5 and blow up at 2.3, four are stable at 2.5 and blow up at 3.7. The default 2.5 is inside the
  limit, and the setup form accepts at most 2.8. Turbulent flow tolerates somewhat more (see above).
- Single precision agrees with double at practical time steps (growth rate within 0.5 % at CFL 1.2 and 2.5), but the
  Blasius growth rate scatters by up to about 13 % for CFL between 0.08 and 0.6
  (41 % at CFL 0.06 in the grid refinement), where the increments approach the rounding error of
  the velocity (wave amplitude 10⁻³). Use `-DOCDNS_DOUBLE` for such runs.

## Android app

Requires JDK 17 and the Android SDK with NDK 27.2.12479018 and CMake 3.22.1 (`android/local.properties` points to the SDK). Run `python3 build.py` first so the app gets the current page, then:

```bash
cd android && ./gradlew assembleDebug
```

The APK is written to `android/app/build/outputs/apk/debug/app-debug.apk`.

### Release build

The workflow `.github/workflows/android-release.yml` builds the release APK on GitHub, starts it on an emulator
(`test/android_smoke.sh`) and signs it. It runs for tags `android-v*` and from the Actions tab; the APK is attached to the
run as `OpenChannelDNS-release`. Signing needs a key, made once and backed up: updates must use the same key.

```bash
keytool -genkeypair -keystore ocdns-release.keystore -storetype PKCS12 -alias ocdns -keyalg RSA -keysize 4096 -validity 10000
```

Add two repository secrets (Settings, Secrets and variables, Actions): `ANDROID_KEYSTORE_BASE64`, the keystore file in
base64, and `ANDROID_KEYSTORE_PASSWORD`, its password. Without them the workflow leaves the APK unsigned.
