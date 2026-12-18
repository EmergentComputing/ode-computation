// Library of polynomial ODEs that compute real functions, in two modes.
//
// Naming convention (both modes): s_1 is the input channel, s_2 is the output, s_3..s_k are internal.
//   gen  (generation): s_1 = t (s_1' = 1, s_1(t0) = t0). The field does not depend on x.
//                      Output y = s_2 read when s_1 = x, i.e. at time t = x.
//   lim  (limit):      s_1 = x (s_1' = 0, s_1(0) = x). Every other channel starts at 0, except a few
//                      variants that start at a fixed constant (noted). Output y = lim_{t->inf} s_2(t).
//
// Variant fields: name, kind, tex [[lhs, rhs]...], initTex, roles (one per variable), rhs(s) -> ds,
//   init(x) -> s0, readout (always 1), dim, minDim (smallest form without the convention), deg,
//   gen: t0 | lim: T(x) suggested end time, dt; optional domain, note,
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


  // ---------- generation -> limit (time compression) ----------
  // Every non-input channel starts at 0. Limit variables: s_1 = x, s_2 = output, s_3 = ramp rho
  // (rho' = 1 - rho, rho = 1 - e^{-t}), [s_4 = tau - t0, only if the gen field uses t], then the gen
  // internals shifted by their starting values (u = g - c, so u(0) = 0).
  // Every gen derivative is multiplied by m = (x - t0)(1 - rho) = d tau/dt; since int_0^inf m dt = x - t0,
  // the internal time tau runs from t0 to x and stops. The generated output y starts at y0 = f(t0), so the
  // output channel is s_2 = y - y0 (1 - rho): it starts at 0 and ends at y(x) because 1 - rho fades.
  function clockify(g) {
    const t0 = g.t0 || 0, uT = !!g.usesT, shift = uT ? 2 : 1;
    const g0 = g.init(), y0 = g0[1], cs = g0.slice(2);
    const num = c => String(+c.toPrecision(6));
    const sub = str => str.replace(/s_(\d+)/g, (_, k) => {
      k = +k;
      if (k === 1) return t0 ? '(s_4 + ' + num(t0) + ')' : 's_4';
      if (k === 2) return y0 ? '(s_2 + ' + (y0 === 1 ? '' : num(y0)) + (y0 === 1 ? '1 - s_3)' : '(1 - s_3))') : 's_2';
      const c = cs[k - 3], kk = k + shift;
      return c ? '(s_' + kk + ' + ' + num(c) + ')' : 's_' + kk;
    });
    const mT = t0 ? '(s_1 - ' + num(t0) + ')(1 - s_3)' : 's_1 (1 - s_3)';
    const mul = r => mT + '\\,\\big(' + sub(r) + '\\big)';
    const tex = [['\\dot s_1', '0'],
      ['\\dot s_2', mul(g.tex[1][1]) + (y0 ? ' + ' + (y0 === 1 ? '' : num(y0)) + '(1 - s_3)' : '')],
      ['\\dot s_3', '1 - s_3']];
    if (uT) tex.push(['\\dot s_4', mT]);
    for (let i = 2; i < g.tex.length; i++) tex.push([g.tex[i][0].replace(/s_(\d+)/, (_, k) => 's_' + (+k + shift)), mul(g.tex[i][1])]);
    const dim = 3 + (uT ? 1 : 0) + cs.length;
    const roles = ['input x', 'output: ' + g.roles[1].replace(/^output:?\s*/, '') + (y0 ? ' (minus a fading ' + num(y0) + ')' : ''),
      'ramp 1 - e^{-t}: elapsed fraction of the clock',
      ...(uT ? ['internal time minus ' + num(t0) + ', runs to x - ' + num(t0)] : []),
      ...g.roles.slice(2).map((r, i) => cs[i] ? r + ' minus ' + num(cs[i]) : r)];
    return {
      name: 'clock (from generation)', kind: 'lim', tex, roles,
      initTex: 's(0) = (' + ['x', ...Array(dim - 1).fill('0')].join(',\\ ') + ')',
      rhs: s => {
        const x = s[0], r = s[2], m = (x - t0) * (1 - r);
        const gs = [uT ? t0 + s[3] : t0, s[1] + y0 * (1 - r), ...s.slice(uT ? 4 : 3).map((u, i) => u + cs[i])];
        const d = g.rhs(gs);
        return [0, m * d[1] + y0 * (1 - r), 1 - r, ...(uT ? [m] : []), ...d.slice(2).map(z => m * z)];
      },
      init: x => [x, ...Array(dim - 1).fill(0)],
      readout: 1, dim, minDim: dim - 1, deg: g.deg + 2,
      T: x => 25 + Math.log(1 + Math.abs(x - t0)), dt: 0.01, domain: g.domain,
      note: 'Any generation system becomes a limit system that starts at 0. The ramp s_3 measures elapsed time; the field is multiplied by (x - t0)(1 - s_3), whose integral is x - t0, so the generation runs to exactly t = x and stops. The generation\'s starting value is subtracted from the output and fades in as the ramp completes.',
    };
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
    add({ id: 'exp', name: 'exponential', texF: 'e^{x}', f: Math.exp, domain: [[-3, 3]], gen: [g], lim: [clockify(g)],
      note: 'No natural attractor computes e^x; the limit form is the clocked generation.' });
  }

  // sin
  {
    const g = gen({ name: 'harmonic oscillator', tex: [['\\dot s_2', 's_3'], ['\\dot s_3', '-s_2']], roles: ['output: sin t', 'cos t'],
      init0: [0, 1], rhs: s => [s[2], -s[1]], minDim: 2, deg: 1 });
    add({ id: 'sin', name: 'sine', texF: '\\sin x', f: Math.sin, domain: [[-6, 6]], gen: [g], lim: [clockify(g)],
      note: 'sin has no implicit equation with a unique root, so the natural limit form is the clock.' });
  }

  // tanh
  {
    const g = gen({ name: 'logistic', tex: [['\\dot s_2', '1 - s_2^2']], roles: ['output: tanh t'], init0: [0],
      rhs: s => [1 - s[1] * s[1]], minDim: 1, deg: 2 });
    add({ id: 'tanh', name: 'hyperbolic tangent', texF: '\\tanh x', f: Math.tanh, domain: [[-3, 3]], gen: [g], lim: [clockify(g)] });
  }

  // erf
  {
    const g = gen({ name: 'gaussian integral', tex: [['\\dot s_2', '\\tfrac{2}{\\sqrt{\\pi}}\\, s_3'], ['\\dot s_3', '-2 s_1 s_3']],
      roles: ['output: erf t', 'e^{-t^2}'], init0: [0, 1], usesT: true,
      rhs: s => [(2 / SQPI) * s[2], -2 * s[0] * s[2]], minDim: 3, deg: 2,
      note: 'The field needs t itself (in e^{-t^2}), so s_1 = t is used, not just a label.' });
    add({ id: 'erf', name: 'error function', texF: '\\operatorname{erf} x', f: erf, domain: [[-3, 3]], gen: [g], lim: [clockify(g)] });
  }

  // arctan
  {
    const g = gen({ name: 'integral of 1/(1+t^2)', tex: [['\\dot s_2', 's_3'], ['\\dot s_3', '-2 s_1 s_3^2']],
      roles: ['output: arctan t', '1/(1+t^2)'], init0: [0, 1], usesT: true,
      rhs: s => [s[2], -2 * s[0] * s[2] * s[2]], minDim: 3, deg: 3 });
    add({ id: 'atan', name: 'arctangent', texF: '\\arctan x', f: Math.atan, domain: [[-5, 5]], gen: [g], lim: [clockify(g)] });
  }

  // 1/(1+x)
  {
    const g = gen({ name: 'quadratic decay', tex: [['\\dot s_2', '-s_2^2']], roles: ['output: 1/(1+t)'], init0: [1],
      rhs: s => [-s[1] * s[1]], minDim: 1, deg: 2 });
    const l = lim({ name: 'linear relaxation', tex: [['\\dot s_2', '1 - s_2 - s_1 s_2']], roles: ['output'],
      initTex: 's(0) = (x,\\ 0)', rhs: s => [1 - s[1] - s[0] * s[1]], init: x => [x, 0], dim: 2, minDim: 2, deg: 2,
      T: x => 25 / (1 + x), note: 'Equilibrium s_2 = 1/(1+x), rate 1+x.' });
    add({ id: 'inv1p', name: 'shifted reciprocal', texF: '\\frac{1}{1+x}', f: x => 1 / (1 + x), domain: [[-0.8, 5]], gen: [g],
      lim: [l, clockify(g)] });
  }

  // 1/x
  {
    const g = gen({ name: 'quadratic decay from t0 = 1', t0: 1, tex: [['\\dot s_2', '-s_2^2']], roles: ['output: 1/t'], init0: [1],
      rhs: s => [-s[1] * s[1]], minDim: 1, deg: 2, domain: [[0.1, 4]],
      note: 'Starts at t0 = 1 because 1/t is singular at 0. One branch only (x > 0).' });
    const mix = lim({ name: 'Newton + gradient', tex: [['\\dot s_2', '(s_1 + s_2)(1 - s_1 s_2)']], roles: ['output'],
      initTex: 's(0) = (x,\\ 0)', rhs: s => [(s[0] + s[1]) * (1 - s[0] * s[1])], init: x => [x, 0], dim: 2, minDim: 2, deg: 3,
      T: x => 25 + 2 * Math.log(1 + 1 / Math.abs(x)),
      note: 'The sum of the gradient flow x(1 - x s) and the Newton flow s(1 - x s). At s_2 = 0 the velocity is x, so it leaves 0 towards the right sign; at 1/x the rate is x^2 + 1 >= 1. The other equilibrium, -x, lies on the far side of 0 and is never reached.' });
    const grad = lim({ name: 'gradient flow', tex: [['\\dot s_2', 's_1\\,(1 - s_1 s_2)']], roles: ['output'],
      initTex: 's(0) = (x,\\ 0)', rhs: s => [s[0] * (1 - s[0] * s[1])], init: x => [x, 0], dim: 2, minDim: 2, deg: 3,
      T: x => 25 / (x * x), note: 'Descent on (1 - x s)^2 / 2. Both signs, rate x^2.' });
    const lin = lim({ name: 'linear relaxation', tex: [['\\dot s_2', '1 - s_1 s_2']], roles: ['output'],
      initTex: 's(0) = (x,\\ 0)', rhs: s => [1 - s[0] * s[1]], init: x => [x, 0], dim: 2, minDim: 2, deg: 2,
      T: x => 25 / x, domain: [[0.1, 4]], note: 'Rate x: slow near 0, unstable for x < 0.' });
    add({ id: 'inv', name: 'reciprocal', texF: '\\frac{1}{x}', f: x => 1 / x, domain: [[-4, -0.1], [0.1, 4]],
      gen: [g], lim: [mix, grad, lin, clockify(g)], note: 'No mode reaches x = 0: there is no finite value there.' });
  }

  // sqrt(x)
  {
    const g = gen({ name: 'from t0 = 1', t0: 1, tex: [['\\dot s_2', '\\tfrac12 s_3'], ['\\dot s_3', '-\\tfrac12 s_3^3']],
      roles: ['output: sqrt t', '1/sqrt t'], init0: [1, 1], rhs: s => [0.5 * s[2], -0.5 * s[2] ** 3], minDim: 2, deg: 3,
      domain: [[0.05, 4]], note: 's_3 = 1/sqrt(t) is singular at t = 0, so it cannot reach x = 0.' });
    const quad = lim({ name: 'quadratic (Newton x 2s)', tex: [['\\dot s_2', 's_1 - s_2^2']], roles: ['output'],
      initTex: 's(0) = (x,\\ 0)', rhs: s => [s[0] - s[1] * s[1]], init: x => [x, 0], dim: 2, minDim: 2, deg: 2,
      T: x => Math.min(400, 5 + 15 / Math.sqrt(x)), note: 's_2(t) = sqrt(x) tanh(sqrt(x) t). Rate 2 sqrt(x).' });
    const newt = lim({ name: 'Newton + inner reciprocal', tex: [['\\dot s_2', '-(s_2^2 - s_1)\\, s_3'], ['\\dot s_3', 'k\\,(1 - 2 s_2 s_3)']],
      roles: ['output', 'inner solver: tracks 1/(2 s_2)'], initTex: 's(0) = (x,\\ 0,\\ 0),\\ k = 10',
      rhs: s => [-(s[1] * s[1] - s[0]) * s[2], 10 * (1 - 2 * s[1] * s[2])], init: x => [x, 0, 0], dim: 3, minDim: 3, deg: 3,
      T: () => 30, dt: 0.005,
      note: 's_3 relaxes linearly and fast (k = 10) towards 1/(2 s_2), so s_2 follows the Newton flow s\' = -(s^2 - x)/(2s): rate about 1 except very near x = 0. A linear inner solver can start at 0; a logistic one could not.' });
    const grad = lim({ name: 'gradient (Newton x 2s^2)', tex: [['\\dot s_2', 's_2\\,(s_1 - s_2^2)']], roles: ['output'],
      initTex: 's(0) = (x,\\ 1)', rhs: s => [s[1] * (s[0] - s[1] * s[1])], init: x => [x, 1], dim: 2, minDim: 2, deg: 3,
      T: x => Math.min(2000, 5 + 15 / x), note: 'Descent on (s^2 - x)^2 / 4. Rate 2x. Starts at s_2 = 1: 0 is an equilibrium of this field, so a zero start would never move.' });
    add({ id: 'sqrt', name: 'square root', texF: '\\sqrt{x}', f: Math.sqrt, domain: [[0, 4]], gen: [g],
      lim: [newt, quad, grad, clockify(g)],
      note: 'Newton, quadratic and gradient trace the same trajectory at different clock speeds.' });
  }

  // sqrt(1+x) (the video)
  {
    const g = gen({ name: 'video system', tex: [['\\dot s_2', '\\tfrac12 s_3'], ['\\dot s_3', '-\\tfrac12 s_3^3']],
      roles: ['output: sqrt(1+t)', '1/sqrt(1+t)'], init0: [1, 1], rhs: s => [0.5 * s[2], -0.5 * s[2] ** 3], minDim: 2, deg: 3 });
    const l = lim({ name: 'video system', tex: [['\\dot s_2', '1 + s_1 - s_2^2']], roles: ['output'], initTex: 's(0) = (x,\\ 0)',
      rhs: s => [1 + s[0] - s[1] * s[1]], init: x => [x, 0], dim: 2, minDim: 2, deg: 2, T: () => 25,
      note: 'From 0 it converges for every x > -1, since 0 lies above the unstable root -sqrt(1+x).' });
    add({ id: 'sqrt1p', name: 'square root of 1+x', texF: '\\sqrt{1+x}', f: x => Math.sqrt(1 + x), domain: [[-0.5, 8]], gen: [g],
      lim: [l, clockify(g)] });
  }

  // ln x
  {
    const g = gen({ name: 'integral of 1/t from t0 = 1', t0: 1, tex: [['\\dot s_2', 's_3'], ['\\dot s_3', '-s_3^2']],
      roles: ['output: ln t', '1/t'], init0: [0, 1], rhs: s => [s[2], -s[2] * s[2]], minDim: 2, deg: 2 });
    const l = lim({ name: 'Newton on e^y = x', tex: [['\\dot s_2', 's_1 (s_3 + 1) - 1'], ['\\dot s_3', '(s_3 + 1)\\,\\big(1 - s_1 (s_3 + 1)\\big)']],
      roles: ['output', 'e^{-s_2} - 1, carried exactly'], initTex: 's(0) = (x,\\ 0,\\ 0)',
      rhs: s => { const w = s[2] + 1; return [s[0] * w - 1, w * (1 - s[0] * w)]; }, init: x => [x, 0, 0], dim: 3, minDim: 3, deg: 3,
      T: x => 30 + 2 * Math.abs(Math.log(x)),
      note: 'Newton flow y\' = x e^{-y} - 1, with s_3 = e^{-y} - 1 carried along (shifted by 1 so it starts at 0). The residual e^y - x decays like e^{-t}.' });
    add({ id: 'ln', name: 'natural logarithm', texF: '\\ln x', f: Math.log, domain: [[0.05, 10]], gen: [g], lim: [l, clockify(g)] });
  }

  // y^5 + y = x
  {
    const g = gen({ name: 'inverse-function ODE', tex: [['\\dot s_2', 's_3'], ['\\dot s_3', '-20 s_2^3 s_3^3']],
      roles: ['output', 'dy/dx = 1/(5 s_2^4 + 1)'], init0: [0, 1], rhs: s => [s[2], -20 * s[1] ** 3 * s[2] ** 3], minDim: 2, deg: 6 });
    const l = lim({ name: 'relaxation on the equation', tex: [['\\dot s_2', 's_1 - s_2^5 - s_2']], roles: ['output'],
      initTex: 's(0) = (x,\\ 0)', rhs: s => [s[0] - s[1] ** 5 - s[1]], init: x => [x, 0], dim: 2, minDim: 2, deg: 5,
      T: () => 25, dt: 0.005,
      note: 'The defining equation as a flow. Rate 5y^4 + 1 >= 1.' });
    add({ id: 'bring', name: 'Bring radical', texF: 'y:\\ y^5 + y = x', f: bring, domain: [[-10, 10]], gen: [g], lim: [l, clockify(g)],
      note: 'No formula in radicals exists; the limit form is just the equation.' });
  }

  // Lambert W
  {
    const g = gen({ name: 'inverse-function ODE', tex: [['\\dot s_2', 's_3 s_4'], ['\\dot s_3', '-s_3^2 s_4'], ['\\dot s_4', '-s_3 s_4^3']],
      roles: ['output: W(t)', 'e^{-W}', '1/(1+W)'], init0: [0, 1, 1],
      rhs: s => [s[2] * s[3], -s[2] * s[2] * s[3], -s[2] * s[3] ** 3], minDim: 3, deg: 4 });
    const l = lim({ name: 'Newton x (1+y)', tex: [['\\dot s_2', 's_1 (s_3 + 1) - s_2'], ['\\dot s_3', '-(s_3 + 1)\\,\\big(s_1 (s_3 + 1) - s_2\\big)']],
      roles: ['output', 'e^{-s_2} - 1, carried exactly'], initTex: 's(0) = (x,\\ 0,\\ 0)',
      rhs: s => { const w = s[2] + 1, d = s[0] * w - s[1]; return [d, -w * d]; }, init: x => [x, 0, 0], dim: 3, minDim: 3, deg: 3, T: () => 40,
      note: 'Equilibrium s_2 = x e^{-s_2}, i.e. s_2 e^{s_2} = x. Rate 1 + s_2. s_3 = e^{-s_2} - 1 is shifted by 1 so it starts at 0.' });
    add({ id: 'lambertw', name: 'Lambert W', texF: 'W(x):\\ W e^{W} = x', f: lambertW, domain: [[-0.3, 6]], gen: [g], lim: [l, clockify(g)] });
  }

  // |x|
  {
    const l = lim({ name: 'quadratic', tex: [['\\dot s_2', 's_1^2 - s_2^2']], roles: ['output'], initTex: 's(0) = (x,\\ 0)',
      rhs: s => [s[0] * s[0] - s[1] * s[1]], init: x => [x, 0], dim: 2, minDim: 2, deg: 2,
      T: x => Math.min(400, 5 + 15 / Math.abs(x)),
      note: 's_2(t) = |x| tanh(|x| t). ReLU is (s_1 + s_2)/2.' });
    add({ id: 'abs', name: 'absolute value', texF: '|x|', f: Math.abs, domain: [[-2, 2]], gen: [], lim: [l],
      noGen: 'Generated functions are analytic; |x| is not analytic at 0.' });
  }

  // sign
  {
    const l = lim({ name: 'bistable with a fading kick', tex: [['\\dot s_2', 's_2 - s_2^3 + s_1 (1 - s_3)'], ['\\dot s_3', '1 - s_3']],
      roles: ['output', 'ramp 1 - e^{-t}: the kick s_1 (1 - s_3) fades'], initTex: 's(0) = (x,\\ 0,\\ 0)',
      rhs: s => [s[1] - s[1] ** 3 + s[0] * (1 - s[2]), 1 - s[2]], init: x => [x, 0, 0], dim: 3, minDim: 1, deg: 3,
      T: x => Math.min(60, 20 + Math.log(1 / Math.abs(x))),
      note: 'Two attractors, +1 and -1. The input enters as a kick x e^{-t} that fades: it pushes s_2 off 0 towards the sign of x, and since the velocity at s_2 = 0 always has the sign of x, s_2 never crosses back. Time grows like log(1/|x|) near 0. The smallest form (1 variable, s(0) = x) needs the output to start at x.' });
    add({ id: 'sign', name: 'sign', texF: '\\operatorname{sign} x', f: Math.sign, domain: [[-1, 1]], gen: [], lim: [l],
      noGen: 'Not continuous, so not analytic.' });
  }

  // Gamma
  {
    const l = lim({ name: 'integral, split at tau = 1',
      tex: [['\\dot s_2', 's_4 + s_6'], ['\\dot s_3', '(1 - s_3)^2'], ['\\dot s_4', 's_4\\,\\big((s_1 - 1)(1 - s_3) - 1\\big)'], ['\\dot s_5', '1 - s_5'],
        ['\\dot s_6', 's_6\\,(1 - s_5 - s_1)']],
      roles: ['output: accumulated integral', 't/(1+t) = 1 - 1/tau', 'tau^{x-1} e^{-tau}', '1 - e^{-t}', 'e^{-xt - e^{-t}}'],
      initTex: 's(0) = (x,\\ 0,\\ 0,\\ e^{-1},\\ 0,\\ e^{-1})',
      rhs: s => { const [x, , r, q, E, h] = s; return [q + h, (1 - r) ** 2, q * ((x - 1) * (1 - r) - 1), 1 - E, h * (1 - E - x)]; },
      init: x => [x, 0, 0, E1, 0, E1], dim: 6, minDim: 6, deg: 3, T: x => 10 + 40 / Math.min(x, 1), dt: 0.02,
      note: 's_4 covers tau in [1, inf) with tau = 1 + t; s_6 covers (0, 1] with tau = e^{-t}. Both decay, so nothing is stiff. s_4 and s_6 start at the integrand value e^{-1}: shifting them to 0 would put e^{-1} constants all over the field.' });
    add({ id: 'gamma', name: 'Gamma', texF: '\\Gamma(x)', f: gamma, domain: [[0.3, 5]], gen: [], lim: [l],
      noGen: 'Hoelder (1887): Gamma satisfies no algebraic differential equation, so no finite polynomial ODE generates it.' });
  }

  const ODELIB = { functions: L, clockify, ref: { gamma, erf, bring, lambertW } };
  if (typeof module !== 'undefined' && module.exports) module.exports = ODELIB;
  else window.ODELIB = ODELIB;
})();
