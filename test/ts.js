"use strict";
/*
 * Tollmien-Schlichting wave test of src/solver.js; the same test as native/ts_main.cpp (two-dimensional waves).
 *   node test/ts.js [mode name]
 * Fails (exit status 1) if the wave error on 64x128 or the order in space is off.
 * Reference waves: test/ts_modes.txt, written by test/ts_modes.py.
 */
const fs = require("fs"), path = require("path");
const { OpenChannelDNS } = require("../src/solver.js");

const tok = fs.readFileSync(path.join(__dirname, "ts_modes.txt"), "utf8").trim().split(/\s+/);
const modes = [];
for (let p = 0; p < tok.length;) {
  const m = { name: tok[p], n: +tok[p + 1], Re: +tok[p + 2], a: +tok[p + 3], b: +tok[p + 4], wr: +tok[p + 5], wi: +tok[p + 6] };
  p += 7;
  m.c = Array.from({ length: 8 }, () => new Float64Array(m.n)); // U, U'', Re/Im of u, v, w
  for (let j = 0; j < m.n; j++) for (let q = 0; q < 8; q++) m.c[q][j] = +tok[p++];
  modes.push(m);
}
function cheb(c, y) {
  const x = 2 * y - 1;
  let b1 = 0, b2 = 0;
  for (let j = c.length - 1; j > 0; j--) { const t = 2 * x * b1 - b2 + c[j]; b2 = b1; b1 = t; }
  return x * b1 - b2 + c[0];
}

function run(m, Nx, Ny, dt, T, eps) {
  const s = new OpenChannelDNS({ Re: m.Re, Lx: 2 * Math.PI / m.a, Lz: 1, Nx, Ny, Nz: 1, stretch: 1.8, amp: 0 });
  const { yc, yf, dyc, dyf, dx } = s;
  // wave with complex amplitude Ar + i Ai at the staggered points
  const wave = (Ar, Ai) => {
    const u = new Float64Array(Nx * Ny), v = new Float64Array(Nx * (Ny + 1));
    for (let j = 0; j < Ny; j++) {
      const ur = cheb(m.c[2], yc[j]), ui = cheb(m.c[3], yc[j]), vr = cheb(m.c[4], yf[j]), vi = cheb(m.c[5], yf[j]);
      for (let i = 0; i < Nx; i++) {
        const f = (r, q, x) => { const C = Math.cos(m.a * x), S = Math.sin(m.a * x); return r * (Ar * C - Ai * S) - q * (Ar * S + Ai * C); };
        u[i + Nx * j] = f(ur, ui, i * dx);
        if (j) v[i + Nx * j] = f(vr, vi, (i + 0.5) * dx);
      }
    }
    return { u, v };
  };
  const q0 = wave(eps, 0);
  s.v.fill(0); s.w.fill(0);
  for (let j = 0; j < Ny; j++) for (let i = 0; i < Nx; i++) {
    s.u[i + Nx * j] = cheb(m.c[0], yc[j]) + q0.u[i + Nx * j];
    if (j) s.v[i + Nx * j] = q0.v[i + Nx * j];
  }
  s.project(1); s.fixFlux(1);
  s.Hu1.fill(0); s.Hv1.fill(0); s.Hw1.fill(0); s.t = 0; s.dt = 0;
  s.forcing = (t, sv) => {
    for (let j = 0; j < Ny; j++) { const F = -sv.nu * cheb(m.c[1], yc[j]); for (let i = 0; i < Nx; i++) sv.Hu[i + Nx * j] += F; }
  };
  for (let q = Math.round(T / dt); q > 0; q--) s.step(dt);
  const g = eps * Math.exp(m.wi * s.t), ex = wave(g * Math.cos(m.wr * s.t), -g * Math.sin(m.wr * s.t));
  let e2 = 0, n2 = 0;
  for (let j = 0; j < Ny; j++) {
    let mean = 0;
    for (let i = 0; i < Nx; i++) mean += s.u[i + Nx * j] / Nx;
    for (let i = 0; i < Nx; i++) {
      const I = i + Nx * j;
      e2 += dyc[j] * (s.u[I] - mean - ex.u[I]) ** 2 + dyf[j] * (s.v[I] - ex.v[I]) ** 2;
      n2 += dyc[j] * ex.u[I] ** 2 + dyf[j] * ex.v[I] ** 2;
    }
  }
  return Math.sqrt(e2 / n2);
}

let failed = 0, runs = 0;
const check = (ok, what) => { if (!ok) { console.log("FAIL: " + what); failed++; } };   // ok is false for NaN
for (const m of modes) {
  if (m.b > 0 || (process.argv[2] && process.argv[2] !== m.name)) continue;
  let prev = 0;
  for (const N of [16, 32, 64]) {
    const dt = 0.04 * 256 / (N * N), e = run(m, N, 2 * N, dt, 15, 1e-6);
    console.log(`${m.name}  ${N}x${2 * N}  dt ${dt.toFixed(5)}  wave error ${e.toExponential(2)}` + (prev ? `  ratio ${(prev / e).toFixed(2)}` : ""));
    if (prev) check(prev / e > 3.7, "order in space");
    if (N === 64) check(e < 0.035, "wave error");
    prev = e; runs++;
  }
}
check(runs > 0, "no two-dimensional wave of this name");
console.log(failed ? "FAIL" : "PASS");
if (failed) process.exitCode = 1;
