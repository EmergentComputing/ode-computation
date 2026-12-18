// Library of polynomial ODEs that compute real functions, in two modes.
//
// Naming convention (both modes): s_1 is the input channel, s_2 is the output, s_3..s_k are internal.
//   gen  (generation): s_1 = t (s_1' = 1, s_1(t0) = t0). The field does not depend on x.
//                      Output y = s_2 read when s_1 = x, i.e. at time t = x.
//   lim  (limit):      s_1 = x (s_1' = 0, s_1(0) = x). Every other s_k(0) is a polynomial in x
//                      (usually a constant). Output y = lim_{t->inf} s_2(t).
//
// Variant fields: name, kind, tex [[lhs, rhs]...], initTex, roles (one per variable), rhs(s) -> ds,
//   init(x) -> s0, readout (always 1), dim, minDim (smallest form without the convention), deg,
//   gen: t0 | lim: T(x) suggested end time, dt; optional domain, note,
//   bound(s) -> guaranteed upper bound on |s_2 - f(x)| computed from the current state (optional),
//   boundTex, boundNote.
// Works as a browser <script> (window.ODELIB) and as a CommonJS module.

(function () {
  const SQPI = Math.sqrt(Math.PI);
  const E1 = Math.exp(-1);

  // ---------- reference implementations ----------
  const LANCZOS = [0.99999999999980993, 676.5203681218851, -1259.1392167224028, 771.32342877765313,
    -176.61502916214059, 12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7];
  function gamma(z) {
    if (z < 0.5) return Math.PI / (Math.sin(Math.PI * z) * gamma(1 - z));
    z -= 1; let a = LANCZOS[0]; const t = z + 7.5;
    for (let i = 1; i < 9; i++) a += LANCZOS[i] / (z + i);
    return Math.sqrt(2 * Math.PI) * Math.pow(t, z + 0.5) * Math.exp(-t) * a;
  }
  function bisect(g, lo, hi) {
    for (let i = 0; i < 200; i++) { const m = 0.5 * (lo + hi); if (g(m) > 0) hi = m; else lo = m; }
    return 0.5 * (lo + hi);
  }
  function erf(x) {
    const n = 2000, h = x / n; let s = 1 + Math.exp(-x * x);
    for (let i = 1; i < n; i++) s += (i % 2 ? 4 : 2) * Math.exp(-((i * h) ** 2));
    return (2 / SQPI) * s * h / 3;
  }
  const bring = x => bisect(y => y ** 5 + y - x, -3, 3);
  const lambertW = x => bisect(y => y * Math.exp(y) - x, -1, 5);

  // bound for "s ~ sqrt(c)" from the residual r = c - s^2 (s >= 0):
  // |s - sqrt c| = |r| / (s + sqrt c)  <=  min(sqrt|r|, |r| / s)
  const sqrtBound = (c, s) => { const r = Math.abs(c - s * s); return s > 0 ? Math.min(Math.sqrt(r), r / s) : Math.sqrt(r); };
  const SQRT_BOUND_TEX = '\\min\\!\\big(\\sqrt{|r|},\\ |r|/s_2\\big)';

  // ---------- generation -> limit (time compression) ----------
  // Gen variables (t, y, internals). Limit variables: s_1 = x, s_2 = y, s_3 = clock c with c(0) = x - t0,
  // [s_4 = internal time tau, only if the gen field uses t], then the gen internals.
  // Every gen derivative is multiplied by c; since int_0^inf c dt = x - t0, tau runs from t0 to x.
  function clockify(g, lip) {
    const t0 = g.t0 || 0, uT = !!g.usesT, shift = uT ? 2 : 1;
    const ren = str => str.replace(/s_(\d+)/g, (_, k) => { k = +k; return 's_' + (k === 1 ? 4 : k === 2 ? 2 : k + shift); });
    const mul = r => r === '1' ? 's_3' : 's_3\\,\\big(' + ren(r) + '\\big)';
    const g0 = g.init();
    const tex = [['\\dot s_1', '0'], ['\\dot s_2', mul(g.tex[1][1])], ['\\dot s_3', '-s_3']];
    if (uT) tex.push(['\\dot s_4', 's_3']);
    for (let i = 2; i < g.tex.length; i++) tex.push([ren(g.tex[i][0]), mul(g.tex[i][1])]);
    const vals = ['x', String(g0[1]), t0 ? 'x - ' + t0 : 'x', ...(uT ? [String(t0)] : []), ...g0.slice(2).map(String)];
    const roles = ['input x', 'output: ' + g.roles[1].replace(/^output:?\s*/, ''), 'clock: remaining time budget',
      ...(uT ? ['internal time, runs from ' + t0 + ' to x'] : []), ...g.roles.slice(2)];
    const v = {
      name: 'clock (from generation)', kind: 'lim', tex, roles,
      initTex: 's(0) = (' + vals.join(',\\ ') + ')',
      rhs: s => {
        const c = s[2], gs = [uT ? s[3] : t0, s[1], ...s.slice(uT ? 4 : 3)], d = g.rhs(gs);
        return [0, c * d[1], -c, ...(uT ? [c] : []), ...d.slice(2).map(z => c * z)];
      },
      init: x => [x, g0[1], x - t0, ...(uT ? [t0] : []), ...g0.slice(2)],
      readout: 1, dim: g.dim + 1 + (uT ? 1 : 0), minDim: g.dim + (uT ? 1 : 0), deg: g.deg + 1,
      T: x => 25 + Math.log(1 + Math.abs(x - t0)), dt: 0.01, domain: g.domain,
      note: 'Any generation system becomes a limit system: the clock s_3 starts with a time budget x - t0 and spends it exponentially fast, so the generation runs to exactly t = x and stops.',
    };
    if (lip) {
      v.bound = s => lip * Math.abs(s[2]);
      v.boundTex = 'L\\,|s_3|,\\ L = ' + (+lip.toPrecision(3));
      v.boundNote = 'The internal clock still has |s_3| time units to run; the output can move at most L (the largest |f\'| on the domain) per unit.';
    }
    return v;
  }

  // helper for generation variants: prepend s_1 = t
  function gen(o) {
    const t0 = o.t0 || 0;
    return Object.assign({ kind: 'gen', t0, readout: 1, dim: o.usesT ? o.minDim : o.minDim + 1 }, o, {
      tex: [['\\dot s_1', '1'], ...o.tex],
      roles: ['time t (the input channel)', ...o.roles],
      initTex: 's(' + t0 + ') = (' + [t0, ...o.init0].join(',\\ ') + ')',
      rhs: s => [1, ...o.rhs(s)],
      init: () => [t0, ...o.init0],
    });
  }
  // helper for limit variants: s_1 = x constant
  function lim(o) {
    return Object.assign({ kind: 'lim', readout: 1, dt: 0.01 }, o, {
      tex: [['\\dot s_1', '0'], ...o.tex],
      roles: ['input x', ...o.roles],
      rhs: s => [0, ...o.rhs(s)],
    });
  }

  const L = [];
  const add = e => { L.push(e); return e; };

  // exp
  {
    const g = gen({ name: 'linear', tex: [['\\dot s_2', 's_2']], roles: ['output: e^t'], init0: [1],
      rhs: s => [s[1]], minDim: 1, deg: 1 });
    add({ id: 'exp', name: 'exponential', texF: 'e^{x}', f: Math.exp, domain: [[-3, 3]], gen: [g], lim: [clockify(g, Math.exp(3))],
      note: 'No natural attractor computes e^x; the limit form is the clocked generation.' });
  }

  // sin
  {
    const g = gen({ name: 'harmonic oscillator', tex: [['\\dot s_2', 's_3'], ['\\dot s_3', '-s_2']], roles: ['output: sin t', 'cos t'],
      init0: [0, 1], rhs: s => [s[2], -s[1]], minDim: 2, deg: 1 });
    add({ id: 'sin', name: 'sine', texF: '\\sin x', f: Math.sin, domain: [[-6, 6]], gen: [g], lim: [clockify(g, 1)],
      note: 'sin has no implicit equation with a unique root, so the natural limit form is the clock.' });
  }

  // tanh
  {
    const g = gen({ name: 'logistic', tex: [['\\dot s_2', '1 - s_2^2']], roles: ['output: tanh t'], init0: [0],
      rhs: s => [1 - s[1] * s[1]], minDim: 1, deg: 2 });
    add({ id: 'tanh', name: 'hyperbolic tangent', texF: '\\tanh x', f: Math.tanh, domain: [[-3, 3]], gen: [g], lim: [clockify(g, 1)] });
  }

  // erf
  {
    const g = gen({ name: 'gaussian integral', tex: [['\\dot s_2', '\\tfrac{2}{\\sqrt{\\pi}}\\, s_3'], ['\\dot s_3', '-2 s_1 s_3']],
      roles: ['output: erf t', 'e^{-t^2}'], init0: [0, 1], usesT: true,
      rhs: s => [(2 / SQPI) * s[2], -2 * s[0] * s[2]], minDim: 3, deg: 2,
      note: 'The field needs t itself (in e^{-t^2}), so s_1 = t is used, not just a label.' });
    add({ id: 'erf', name: 'error function', texF: '\\operatorname{erf} x', f: erf, domain: [[-3, 3]], gen: [g], lim: [clockify(g, 2 / SQPI)] });
  }

  // arctan
  {
    const g = gen({ name: 'integral of 1/(1+t^2)', tex: [['\\dot s_2', 's_3'], ['\\dot s_3', '-2 s_1 s_3^2']],
      roles: ['output: arctan t', '1/(1+t^2)'], init0: [0, 1], usesT: true,
      rhs: s => [s[2], -2 * s[0] * s[2] * s[2]], minDim: 3, deg: 3 });
    add({ id: 'atan', name: 'arctangent', texF: '\\arctan x', f: Math.atan, domain: [[-5, 5]], gen: [g], lim: [clockify(g, 1)] });
  }

  // 1/(1+x)
  {
    const g = gen({ name: 'quadratic decay', tex: [['\\dot s_2', '-s_2^2']], roles: ['output: 1/(1+t)'], init0: [1],
      rhs: s => [-s[1] * s[1]], minDim: 1, deg: 2 });
    const l = lim({ name: 'linear relaxation', tex: [['\\dot s_2', '1 - s_2 - s_1 s_2']], roles: ['output'],
      initTex: 's(0) = (x,\\ 0)', rhs: s => [1 - s[1] - s[0] * s[1]], init: x => [x, 0], dim: 2, minDim: 2, deg: 2,
      T: x => 25 / (1 + x), note: 'Equilibrium s_2 = 1/(1+x), rate 1+x.',
      bound: s => Math.abs(1 - (1 + s[0]) * s[1]) / (1 + s[0]), boundTex: '|1 - (1+s_1) s_2| \\,/\\, (1+s_1)',
      boundNote: 'Exact: the residual divided by the slope.' });
    add({ id: 'inv1p', name: 'shifted reciprocal', texF: '\\frac{1}{1+x}', f: x => 1 / (1 + x), domain: [[-0.8, 5]], gen: [g],
      lim: [l, clockify(g, 25)] });
  }

  // 1/x
  {
    const g = gen({ name: 'quadratic decay from t0 = 1', t0: 1, tex: [['\\dot s_2', '-s_2^2']], roles: ['output: 1/t'], init0: [1],
      rhs: s => [-s[1] * s[1]], minDim: 1, deg: 2, domain: [[0.1, 4]],
      note: 'Starts at t0 = 1 because 1/t is singular at 0. One branch only (x > 0).' });
    const bound = s => Math.abs(1 - s[0] * s[1]) / Math.abs(s[0]);
    const bx = { bound, boundTex: '|1 - s_1 s_2| \\,/\\, |s_1|', boundNote: 'Exact: the residual divided by the slope.' };
    const logi = lim({ name: 'logistic (continuous Newton)', tex: [['\\dot s_2', 's_2\\,(1 - s_1 s_2)']], roles: ['output'],
      initTex: 's(0) = (x,\\ x)', rhs: s => [s[1] * (1 - s[0] * s[1])], init: x => [x, x], dim: 2, minDim: 2, deg: 3,
      T: x => 25 + 2 * Math.log(1 + 1 / Math.abs(x)), ...bx,
      note: 'Rate 1 for every x. Starting at s_2 = x puts it on the right side of the unstable s_2 = 0. Euler with step 1 is Newton: s <- s(2 - x s).' });
    const grad = lim({ name: 'gradient flow', tex: [['\\dot s_2', 's_1\\,(1 - s_1 s_2)']], roles: ['output'],
      initTex: 's(0) = (x,\\ 0)', rhs: s => [s[0] * (1 - s[0] * s[1])], init: x => [x, 0], dim: 2, minDim: 2, deg: 3,
      T: x => 25 / (x * x), ...bx, note: 'Descent on (1 - x s)^2 / 2. Both signs, rate x^2.' });
    const lin = lim({ name: 'linear relaxation', tex: [['\\dot s_2', '1 - s_1 s_2']], roles: ['output'],
      initTex: 's(0) = (x,\\ 0)', rhs: s => [1 - s[0] * s[1]], init: x => [x, 0], dim: 2, minDim: 2, deg: 2,
      T: x => 25 / x, domain: [[0.1, 4]], ...bx, note: 'Rate x: slow near 0, unstable for x < 0.' });
    add({ id: 'inv', name: 'reciprocal', texF: '\\frac{1}{x}', f: x => 1 / x, domain: [[-4, -0.1], [0.1, 4]],
      gen: [g], lim: [logi, grad, lin, clockify(g, 100)], note: 'No mode reaches x = 0: there is no finite value there.' });
  }

  // sqrt(x)
  {
    const g = gen({ name: 'from t0 = 1', t0: 1, tex: [['\\dot s_2', '\\tfrac12 s_3'], ['\\dot s_3', '-\\tfrac12 s_3^3']],
      roles: ['output: sqrt t', '1/sqrt t'], init0: [1, 1], rhs: s => [0.5 * s[2], -0.5 * s[2] ** 3], minDim: 2, deg: 3,
      domain: [[0.05, 4]], note: 's_3 = 1/sqrt(t) is singular at t = 0, so it cannot reach x = 0.' });
    const bx = { bound: s => sqrtBound(s[0], s[1]), boundTex: SQRT_BOUND_TEX + ',\\ r = s_1 - s_2^2',
      boundNote: 'From the residual: |s - sqrt x| = |r| / (s + sqrt x).' };
    const quad = lim({ name: 'quadratic (Newton x 2s)', tex: [['\\dot s_2', 's_1 - s_2^2']], roles: ['output'],
      initTex: 's(0) = (x,\\ 0)', rhs: s => [s[0] - s[1] * s[1]], init: x => [x, 0], dim: 2, minDim: 2, deg: 2,
      T: x => Math.min(400, 5 + 15 / Math.sqrt(x)), ...bx, note: 's_2(t) = sqrt(x) tanh(sqrt(x) t). Rate 2 sqrt(x).' });
    const newt = lim({ name: 'Newton + inner reciprocal', tex: [['\\dot s_2', '-(s_2^2 - s_1)\\, s_3'], ['\\dot s_3', 'k\\, s_3\\,(1 - 2 s_2 s_3)']],
      roles: ['output', 'inner solver: tracks 1/(2 s_2)'], initTex: 's(0) = (x,\\ 1,\\ \\tfrac12),\\ k = 10',
      rhs: s => [-(s[1] * s[1] - s[0]) * s[2], 10 * s[2] * (1 - 2 * s[1] * s[2])], init: x => [x, 1, 0.5], dim: 3, minDim: 3, deg: 3,
      T: () => 30, dt: 0.005, ...bx,
      note: 's_3 is a fast logistic solver for 1/(2 s_2), so s_2 follows the Newton flow s\' = -(s^2 - x)/(2s): rate about 1 for every x.' });
    const grad = lim({ name: 'gradient (Newton x 2s^2)', tex: [['\\dot s_2', 's_2\\,(s_1 - s_2^2)']], roles: ['output'],
      initTex: 's(0) = (x,\\ 1)', rhs: s => [s[1] * (s[0] - s[1] * s[1])], init: x => [x, 1], dim: 2, minDim: 2, deg: 3,
      T: x => Math.min(2000, 5 + 15 / x), ...bx, note: 'Descent on (s^2 - x)^2 / 4. Rate 2x.' });
    add({ id: 'sqrt', name: 'square root', texF: '\\sqrt{x}', f: Math.sqrt, domain: [[0, 4]], gen: [g],
      lim: [newt, quad, grad, clockify(g, 1 / (2 * Math.sqrt(0.05)))],
      note: 'Newton, quadratic and gradient trace the same trajectory at different clock speeds.' });
  }

  // sqrt(1+x) (the video)
  {
    const g = gen({ name: 'video system', tex: [['\\dot s_2', '\\tfrac12 s_3'], ['\\dot s_3', '-\\tfrac12 s_3^3']],
      roles: ['output: sqrt(1+t)', '1/sqrt(1+t)'], init0: [1, 1], rhs: s => [0.5 * s[2], -0.5 * s[2] ** 3], minDim: 2, deg: 3 });
    const l = lim({ name: 'video system', tex: [['\\dot s_2', '1 + s_1 - s_2^2']], roles: ['output'], initTex: 's(0) = (x,\\ x)',
      rhs: s => [1 + s[0] - s[1] * s[1]], init: x => [x, x], dim: 2, minDim: 2, deg: 2, T: () => 25,
      bound: s => sqrtBound(1 + s[0], s[1]), boundTex: SQRT_BOUND_TEX + ',\\ r = 1 + s_1 - s_2^2',
      boundNote: 'Valid once s_2 > 0.', note: 'Needs s_2(0) > -sqrt(1+x).' });
    add({ id: 'sqrt1p', name: 'square root of 1+x', texF: '\\sqrt{1+x}', f: x => Math.sqrt(1 + x), domain: [[-0.5, 8]], gen: [g],
      lim: [l, clockify(g, 1 / (2 * Math.sqrt(0.5)))] });
  }

  // ln x
  {
    const g = gen({ name: 'integral of 1/t from t0 = 1', t0: 1, tex: [['\\dot s_2', 's_3'], ['\\dot s_3', '-s_3^2']],
      roles: ['output: ln t', '1/t'], init0: [0, 1], rhs: s => [s[2], -s[2] * s[2]], minDim: 2, deg: 2 });
    const l = lim({ name: 'Newton on e^y = x', tex: [['\\dot s_2', 's_1 s_3 - 1'], ['\\dot s_3', 's_3\\,(1 - s_1 s_3)']],
      roles: ['output', 'e^{-s_2}, carried exactly'], initTex: 's(0) = (x,\\ 0,\\ 1)',
      rhs: s => [s[0] * s[2] - 1, s[2] * (1 - s[0] * s[2])], init: x => [x, 0, 1], dim: 3, minDim: 3, deg: 3,
      T: x => 30 + 2 * Math.abs(Math.log(x)),
      bound: s => Math.abs(Math.log(s[0] * s[2])), boundTex: '|\\ln(s_1 s_3)|',
      boundNote: 'Since s_3 = e^{-s_2} exactly, s_2 - ln x = -ln(x s_3).',
      note: 'Newton flow y\' = x e^{-y} - 1 with s_3 = e^{-y} carried along (s_3(0) = e^0). The residual e^y - x decays like e^{-t}.' });
    add({ id: 'ln', name: 'natural logarithm', texF: '\\ln x', f: Math.log, domain: [[0.05, 10]], gen: [g], lim: [l, clockify(g, 20)] });
  }

  // y^5 + y = x
  {
    const g = gen({ name: 'inverse-function ODE', tex: [['\\dot s_2', 's_3'], ['\\dot s_3', '-20 s_2^3 s_3^3']],
      roles: ['output', 'dy/dx = 1/(5 s_2^4 + 1)'], init0: [0, 1], rhs: s => [s[2], -20 * s[1] ** 3 * s[2] ** 3], minDim: 2, deg: 6 });
    const l = lim({ name: 'relaxation on the equation', tex: [['\\dot s_2', 's_1 - s_2^5 - s_2']], roles: ['output'],
      initTex: 's(0) = (x,\\ 0)', rhs: s => [s[0] - s[1] ** 5 - s[1]], init: x => [x, 0], dim: 2, minDim: 2, deg: 5,
      T: () => 25, dt: 0.005,
      bound: s => Math.abs(s[0] - s[1] ** 5 - s[1]), boundTex: '|s_1 - s_2^5 - s_2|',
      boundNote: 'y^5 + y has slope at least 1, so the error is at most the residual.',
      note: 'The defining equation as a flow. Rate 5y^4 + 1 >= 1.' });
    add({ id: 'bring', name: 'Bring radical', texF: 'y:\\ y^5 + y = x', f: bring, domain: [[-10, 10]], gen: [g], lim: [l, clockify(g, 1)],
      note: 'No formula in radicals exists; the limit form is just the equation.' });
  }

  // Lambert W
  {
    const g = gen({ name: 'inverse-function ODE', tex: [['\\dot s_2', 's_3 s_4'], ['\\dot s_3', '-s_3^2 s_4'], ['\\dot s_4', '-s_3 s_4^3']],
      roles: ['output: W(t)', 'e^{-W}', '1/(1+W)'], init0: [0, 1, 1],
      rhs: s => [s[2] * s[3], -s[2] * s[2] * s[3], -s[2] * s[3] ** 3], minDim: 3, deg: 4 });
    const l = lim({ name: 'Newton x (1+y)', tex: [['\\dot s_2', 's_1 s_3 - s_2'], ['\\dot s_3', '-s_3\\,(s_1 s_3 - s_2)']],
      roles: ['output', 'e^{-s_2}, carried exactly'], initTex: 's(0) = (x,\\ 0,\\ 1)',
      rhs: s => { const d = s[0] * s[2] - s[1]; return [d, -s[2] * d]; }, init: x => [x, 0, 1], dim: 3, minDim: 3, deg: 3, T: () => 40,
      note: 'Equilibrium s_2 = x e^{-s_2}, i.e. s_2 e^{s_2} = x. Rate 1 + s_2. No simple bound: the slope of y e^y vanishes at y = -1.' });
    add({ id: 'lambertw', name: 'Lambert W', texF: 'W(x):\\ W e^{W} = x', f: lambertW, domain: [[-0.3, 6]], gen: [g], lim: [l, clockify(g, 3.2)] });
  }

  // |x|
  {
    const l = lim({ name: 'quadratic', tex: [['\\dot s_2', 's_1^2 - s_2^2']], roles: ['output'], initTex: 's(0) = (x,\\ 0)',
      rhs: s => [s[0] * s[0] - s[1] * s[1]], init: x => [x, 0], dim: 2, minDim: 2, deg: 2,
      T: x => Math.min(400, 5 + 15 / Math.abs(x)),
      bound: s => sqrtBound(s[0] * s[0], s[1]), boundTex: SQRT_BOUND_TEX + ',\\ r = s_1^2 - s_2^2',
      note: 's_2(t) = |x| tanh(|x| t). ReLU is (s_1 + s_2)/2.' });
    add({ id: 'abs', name: 'absolute value', texF: '|x|', f: Math.abs, domain: [[-2, 2]], gen: [], lim: [l],
      noGen: 'Generated functions are analytic; |x| is not analytic at 0.' });
  }

  // sign
  {
    const l = lim({ name: 'bistable', tex: [['\\dot s_2', 's_2 - s_2^3']], roles: ['output'], initTex: 's(0) = (x,\\ x)',
      rhs: s => [s[1] - s[1] ** 3], init: x => [x, x], dim: 2, minDim: 1, deg: 3,
      T: x => Math.min(60, 20 + Math.log(1 / Math.abs(x))),
      bound: s => Math.abs(1 - Math.abs(s[1])), boundTex: '\\big|1 - |s_2|\\big|',
      boundNote: 'The sign of s_2 never changes, so only the distance to +-1 is left.',
      note: 'Two attractors, two basins. s_1 is not used by the field: the input lives in the starting point of s_2. Time grows like log(1/|x|) near 0.' });
    add({ id: 'sign', name: 'sign', texF: '\\operatorname{sign} x', f: Math.sign, domain: [[-1, 1]], gen: [], lim: [l],
      noGen: 'Not continuous, so not analytic.' });
  }

  // Gamma
  {
    const l = lim({ name: 'integral, split at tau = 1',
      tex: [['\\dot s_2', 's_4 + s_6'], ['\\dot s_3', '-s_3^2'], ['\\dot s_4', 's_4\\,\\big((s_1 - 1) s_3 - 1\\big)'], ['\\dot s_5', '-s_5'],
        ['\\dot s_6', 's_6\\,(s_5 - s_1)']],
      roles: ['output: accumulated integral', '1/tau, tau = 1 + t', 'tau^{x-1} e^{-tau}', 'e^{-t}', 'e^{-xt - e^{-t}}'],
      initTex: 's(0) = (x,\\ 0,\\ 1,\\ e^{-1},\\ 1,\\ e^{-1})',
      rhs: s => { const [x, , r, q, E, h] = s; return [q + h, -r * r, q * ((x - 1) * r - 1), -E, h * (E - x)]; },
      init: x => [x, 0, 1, E1, 1, E1], dim: 6, minDim: 6, deg: 3, T: x => 10 + 40 / Math.min(x, 1), dt: 0.02,
      bound: s => {
        const [x, , r, q, E, h] = s, tailH = h * Math.exp(E) / x;
        const tailQ = x <= 1 ? q : ((x - 1) * r < 1 ? q / (1 - (x - 1) * r) : Infinity);
        return tailH + tailQ;
      },
      boundTex: '\\tfrac{s_6\\, e^{s_5}}{s_1} + \\tfrac{s_4}{1 - (s_1 - 1)^+ s_3}',
      boundNote: 'The integral still to come: the h-tail is at most e^{-xt}/x = h e^{s_5}/x, and the incomplete-Gamma tail is at most q/(1 - (x-1)/tau).',
      note: 's_4 covers tau in [1, inf) with tau = 1 + t; s_6 covers (0, 1] with tau = e^{-t}. Both decay, so nothing is stiff.' });
    add({ id: 'gamma', name: 'Gamma', texF: '\\Gamma(x)', f: gamma, domain: [[0.3, 5]], gen: [], lim: [l],
      noGen: 'Hoelder (1887): Gamma satisfies no algebraic differential equation, so no finite polynomial ODE generates it.' });
  }

  const ODELIB = { functions: L, clockify, ref: { gamma, erf, bring, lambertW } };
  if (typeof module !== 'undefined' && module.exports) module.exports = ODELIB;
  else window.ODELIB = ODELIB;
})();
