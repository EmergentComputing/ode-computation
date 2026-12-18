// Simulates every system in library.js with RK4 and compares to the reference function.
// Also checks the naming convention (s_1 input, s_2 output), dimensions, and that every
// error bound really is >= the true error along the trajectory.
// node odelib/verify.js   -> prints a table and writes odelib/TABLE.md
const fs = require('fs');
const path = require('path');
const LIB = require('./library.js');

function rk4(rhs, s, t0, t1, dtMax) {
  const n = Math.max(1, Math.ceil(Math.abs(t1 - t0) / dtMax)), h = (t1 - t0) / n;
  for (let i = 0; i < n; i++) {
    const k1 = rhs(s);
    const k2 = rhs(s.map((v, j) => v + 0.5 * h * k1[j]));
    const k3 = rhs(s.map((v, j) => v + 0.5 * h * k2[j]));
    const k4 = rhs(s.map((v, j) => v + h * k3[j]));
    s = s.map((v, j) => v + h * (k1[j] + 2 * k2[j] + 2 * k3[j] + k4[j]) / 6);
  }
  return s;
}
function samples(domain, n) {
  const out = [];
  for (const [a, b] of domain) for (let i = 0; i < n; i++) out.push(a + (b - a) * (i + 0.5) / n);
  return out;
}

const rows = [], problems = [];
for (const F of LIB.functions) {
  for (const v of [...F.gen, ...F.lim]) {
    const tag = F.id + ' / ' + v.kind + ' / ' + v.name;
    const s0 = v.init(0.7);
    if (s0.length !== v.dim) problems.push(tag + ': init has ' + s0.length + ' vars, dim says ' + v.dim);
    if (v.tex.length !== v.dim) problems.push(tag + ': tex has ' + v.tex.length + ' lines, dim ' + v.dim);
    if (v.roles.length !== v.dim) problems.push(tag + ': roles has ' + v.roles.length + ', dim ' + v.dim);
    if (v.readout !== 1) problems.push(tag + ': readout is not s_2');
    if (v.kind === 'lim' && (s0[0] !== 0.7 || v.rhs(s0)[0] !== 0)) problems.push(tag + ': s_1 is not the constant input');
    if (v.kind === 'gen' && v.rhs(s0)[0] !== 1) problems.push(tag + ': s_1 is not time');

    const xs = samples(v.domain || F.domain, 7);
    let worst = 0, Tmax = 0, bviol = 0;
    for (const x of xs) {
      const r = F.f(x);
      let y;
      if (v.kind === 'gen') y = rk4(v.rhs, v.init(x), v.t0 || 0, x, 0.002)[1];
      else {
        const T = v.T(x); Tmax = Math.max(Tmax, T);
        let s = v.init(x), t = 0;
        for (const tt of [0.5, 1, 2, 5, 10, T].filter(z => z <= T)) {
          s = rk4(v.rhs, s, t, tt, v.dt || 0.01); t = tt;
          if (v.bound) { const e = Math.abs(s[1] - r), b = v.bound(s); if (e > b * (1 + 1e-6) + 2e-6 * Math.max(1, Math.abs(r))) bviol = Math.max(bviol, e - b); }
        }
        y = s[1];
      }
      const e = Math.abs(y - r) / Math.max(1, Math.abs(r));
      if (!(e <= worst)) worst = e;
    }
    if (bviol) problems.push(tag + ': bound violated by ' + bviol.toExponential(2));
    rows.push({ f: F.id, mode: v.kind, name: v.name, dim: v.dim, min: v.minDim, deg: v.deg, err: worst,
      T: v.kind === 'lim' ? Tmax.toFixed(0) : 't = x', bound: v.bound ? 'yes' : '' });
  }
  if (!F.gen.length) rows.push({ f: F.id, mode: 'gen', name: 'none: ' + F.noGen, dim: '', min: '', deg: '', err: null, T: '', bound: '' });
}

const fmt = e => e === null ? '' : (isNaN(e) ? 'NaN' : e.toExponential(1));
for (const r of rows) console.log([r.f.padEnd(9), r.mode, String(r.dim).padStart(2), String(r.min).padStart(2), String(r.deg).padStart(2),
  fmt(r.err).padStart(8), String(r.T).padStart(6), r.bound.padEnd(3), r.name].join('  '));
console.log(problems.length ? '\nPROBLEMS:\n' + problems.join('\n') : '\nall convention, dimension and bound checks passed');

const md = ['| function | mode | variant | dim | min dim | degree | max rel. error | end time | error bound |', '|---|---|---|---|---|---|---|---|---|',
  ...rows.map(r => `| ${r.f} | ${r.mode} | ${r.name} | ${r.dim} | ${r.min} | ${r.deg} | ${fmt(r.err)} | ${r.T} | ${r.bound} |`)].join('\n');
fs.writeFileSync(path.join(__dirname, 'TABLE.md'), md + '\n');
