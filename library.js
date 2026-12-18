// Library of polynomial ODEs that compute real functions, in two modes.
//
// Naming convention (both modes): s_1 is the input channel, s_2 is the output, s_3..s_k are internal.
//   gen  (generation): s_1 = t (s_1' = 1, s_1(t0) = t0). The field does not depend on x.
//                      Output y = s_2 read when s_1 = x, i.e. at time t = x.
//   lim  (limit):      s_1 = x (s_1' = 0, s_1(0) = x). Every other channel starts at 0, except a few
//                      variants that start at a fixed constant (noted). Output y = lim_{t->inf} s_2(t).
//
// Variant fields: name, kind, tex [[lhs, rhs]...], initTex, roles (one per variable), rhs(s) -> ds,
//   init(x) -> s0, readout (always 1), dim, minDim (variables if s_1 were not spent on the input), deg,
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
    const roles = ['input x', 'output',
      'ramp 1 − e⁻ᵗ',
      ...(uT ? ['internal time − ' + num(t0)] : []),
      ...g.roles.slice(2).map((r, i) => cs[i] ? r + ' − ' + num(cs[i]) : r)];
    return {
      name: 'generation, run until t = x', kind: 'lim', tex, roles,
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
      note: 'The generation system with a slowed clock. Its equations are multiplied by (x − t₀)(1 − s₃), which adds up to x − t₀ over all time, so its internal time goes from t₀ to x and stops. s₂ then holds f(x).',
    };
  }

  // helper for generation variants: prepend s_1 = t
  function gen(o) {
    const t0 = o.t0 || 0;
    return Object.assign({ kind: 'gen', t0, readout: 1, dim: o.usesT ? o.minDim : o.minDim + 1 }, o, {
      tex: [['\\dot s_1', '1'], ...o.tex],
      roles: ['time t', ...o.roles],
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
    const g = gen({ name: 'linear', tex: [['\\dot s_2', 's_2']], roles: ['output: eᵗ'], init0: [1],
      rhs: s => [s[1]], minDim: 1, deg: 1 });
    add({ id: 'exp', name: 'exponential', texF: 'e^{x}', f: Math.exp, domain: [[-3, 3]], gen: [g], lim: [clockify(g)] });
  }

  // sin
  {
    const g = gen({ name: 'oscillator', tex: [['\\dot s_2', 's_3'], ['\\dot s_3', '-s_2']], roles: ['output: sin t', 'cos t'],
      init0: [0, 1], rhs: s => [s[2], -s[1]], minDim: 2, deg: 1 });
    add({ id: 'sin', name: 'sine', texF: '\\sin x', f: Math.sin, domain: [[-6, 6]], gen: [g], lim: [clockify(g)] });
  }

  // tanh
  {
    const g = gen({ name: 'logistic', tex: [['\\dot s_2', '1 - s_2^2']], roles: ['output: tanh t'], init0: [0],
      rhs: s => [1 - s[1] * s[1]], minDim: 1, deg: 2 });
    add({ id: 'tanh', name: 'hyperbolic tangent', texF: '\\tanh x', f: Math.tanh, domain: [[-3, 3]], gen: [g], lim: [clockify(g)] });
  }

  // erf
  {
    const g = gen({ name: 'integral of the Gaussian', tex: [['\\dot s_2', '\\tfrac{2}{\\sqrt{\\pi}}\\, s_3'], ['\\dot s_3', '-2 s_1 s_3']],
      roles: ['output: erf t', 'exp(−t²)'], init0: [0, 1], usesT: true,
      rhs: s => [(2 / SQPI) * s[2], -2 * s[0] * s[2]], minDim: 3, deg: 2,
      note: 'The equation for s₃ uses t, so s₁ = t takes part in the computation.' });
    add({ id: 'erf', name: 'error function', texF: '\\operatorname{erf} x', f: erf, domain: [[-3, 3]], gen: [g], lim: [clockify(g)] });
  }

  // arctan
  {
    const g = gen({ name: 'integral of 1/(1+t²)', tex: [['\\dot s_2', 's_3'], ['\\dot s_3', '-2 s_1 s_3^2']],
      roles: ['output: arctan t', '1/(1+t²)'], init0: [0, 1], usesT: true,
      rhs: s => [s[2], -2 * s[0] * s[2] * s[2]], minDim: 3, deg: 3 });
    add({ id: 'atan', name: 'arctangent', texF: '\\arctan x', f: Math.atan, domain: [[-5, 5]], gen: [g], lim: [clockify(g)] });
  }

  // 1/(1+x)
  {
    const g = gen({ name: 'quadratic decay', tex: [['\\dot s_2', '-s_2^2']], roles: ['output: 1/(1+t)'], init0: [1],
      rhs: s => [-s[1] * s[1]], minDim: 1, deg: 2 });
    const l = lim({ name: 'linear', tex: [['\\dot s_2', '1 - s_2 - s_1 s_2']], roles: ['output'],
      initTex: 's(0) = (x,\\ 0)', rhs: s => [1 - s[1] - s[0] * s[1]], init: x => [x, 0], dim: 2, minDim: 2, deg: 2,
      T: x => 25 / (1 + x), note: 'Settles at 1/(1+x) at rate 1 + x.' });
    add({ id: 'inv1p', name: 'shifted reciprocal', texF: '\\frac{1}{1+x}', f: x => 1 / (1 + x), domain: [[-0.8, 5]], gen: [g],
      lim: [l, clockify(g)] });
  }

  // 1/x
  {
    const g = gen({ name: 'quadratic decay', t0: 1, tex: [['\\dot s_2', '-s_2^2']], roles: ['output: 1/t'], init0: [1],
      rhs: s => [-s[1] * s[1]], minDim: 1, deg: 2, domain: [[0.1, 4]],
      note: 'Starts at t₀ = 1 because 1/t is infinite at 0. Works for x > 0 only.' });
    const mix = lim({ name: 'Newton + gradient', tex: [['\\dot s_2', '(s_1 + s_2)(1 - s_1 s_2)']], roles: ['output'],
      initTex: 's(0) = (x,\\ 0)', rhs: s => [(s[0] + s[1]) * (1 - s[0] * s[1])], init: x => [x, 0], dim: 2, minDim: 2, deg: 3,
      T: x => 25 + 2 * Math.log(1 + 1 / Math.abs(x)),
      note: 'The sum of the gradient flow x(1 − xs) and the Newton flow s(1 − xs). From 0 it moves towards 1/x for either sign of x, at rate x² + 1.' });
    const grad = lim({ name: 'gradient', tex: [['\\dot s_2', 's_1\\,(1 - s_1 s_2)']], roles: ['output'],
      initTex: 's(0) = (x,\\ 0)', rhs: s => [s[0] * (1 - s[0] * s[1])], init: x => [x, 0], dim: 2, minDim: 2, deg: 3,
      T: x => 25 / (x * x), note: 'Gradient descent on (1 − xs)²/2. Works for either sign, at rate x².' });
    const lin = lim({ name: 'linear', tex: [['\\dot s_2', '1 - s_1 s_2']], roles: ['output'],
      initTex: 's(0) = (x,\\ 0)', rhs: s => [1 - s[0] * s[1]], init: x => [x, 0], dim: 2, minDim: 2, deg: 2,
      T: x => 25 / x, domain: [[0.1, 4]], note: 'Rate x: slow near 0, and unstable for x < 0.' });
    add({ id: 'inv', name: 'reciprocal', texF: '\\frac{1}{x}', f: x => 1 / x, domain: [[-4, -0.1], [0.1, 4]],
      gen: [g], lim: [mix, grad, lin, clockify(g)] });
  }

  // sqrt(x)
  {
    const g = gen({ name: 'with helper 1/√t', t0: 1, tex: [['\\dot s_2', '\\tfrac12 s_3'], ['\\dot s_3', '-\\tfrac12 s_3^3']],
      roles: ['output: √t', '1/√t'], init0: [1, 1], rhs: s => [0.5 * s[2], -0.5 * s[2] ** 3], minDim: 2, deg: 3,
      domain: [[0.05, 4]], note: 'Starts at t₀ = 1 because 1/√t is infinite at 0.' });
    const quad = lim({ name: 'quadratic', tex: [['\\dot s_2', 's_1 - s_2^2']], roles: ['output'],
      initTex: 's(0) = (x,\\ 0)', rhs: s => [s[0] - s[1] * s[1]], init: x => [x, 0], dim: 2, minDim: 2, deg: 2,
      T: x => Math.min(400, 5 + 15 / Math.sqrt(x)), note: 's₂(t) = √x tanh(√x t). Rate 2√x, slow near x = 0.' });
    const newt = lim({ name: 'Newton', tex: [['\\dot s_2', '-(s_2^2 - s_1)\\, s_3'], ['\\dot s_3', 'k\\,(1 - 2 s_2 s_3)']],
      roles: ['output', 'follows 1/(2 s₂)'], initTex: 's(0) = (x,\\ 0,\\ 0),\\ k = 10',
      rhs: s => [-(s[1] * s[1] - s[0]) * s[2], 10 * (1 - 2 * s[1] * s[2])], init: x => [x, 0, 0], dim: 3, minDim: 3, deg: 3,
      T: () => 30, dt: 0.005,
      note: 's₃ quickly follows 1/(2s₂), so s₂ follows Newton\'s flow s′ = −(s² − x)/(2s). Rate about 1 for every x except very close to 0.' });
    const grad = lim({ name: 'gradient', tex: [['\\dot s_2', 's_2\\,(s_1 - s_2^2)']], roles: ['output'],
      initTex: 's(0) = (x,\\ 1)', rhs: s => [s[1] * (s[0] - s[1] * s[1])], init: x => [x, 1], dim: 2, minDim: 2, deg: 3,
      T: x => Math.min(2000, 5 + 15 / x), note: 'Gradient descent on (s² − x)²/4, at rate 2x. Starts at s₂ = 1: from 0 it would not move, since 0 is an equilibrium.' });
    add({ id: 'sqrt', name: 'square root', texF: '\\sqrt{x}', f: Math.sqrt, domain: [[0, 4]], gen: [g],
      lim: [newt, quad, grad, clockify(g)],
      note: 'Newton, quadratic and gradient follow the same path at different speeds.' });
  }

  // sqrt(1+x)
  {
    const g = gen({ name: 'with helper 1/√(1+t)', tex: [['\\dot s_2', '\\tfrac12 s_3'], ['\\dot s_3', '-\\tfrac12 s_3^3']],
      roles: ['output: √(1+t)', '1/√(1+t)'], init0: [1, 1], rhs: s => [0.5 * s[2], -0.5 * s[2] ** 3], minDim: 2, deg: 3 });
    const l = lim({ name: 'quadratic', tex: [['\\dot s_2', '1 + s_1 - s_2^2']], roles: ['output'], initTex: 's(0) = (x,\\ 0)',
      rhs: s => [1 + s[0] - s[1] * s[1]], init: x => [x, 0], dim: 2, minDim: 2, deg: 2, T: () => 25,
      note: 'Settles at √(1+x) for every x > −1.' });
    add({ id: 'sqrt1p', name: 'square root of 1+x', texF: '\\sqrt{1+x}', f: x => Math.sqrt(1 + x), domain: [[-0.5, 8]], gen: [g],
      lim: [l, clockify(g)] });
  }

  // ln x
  {
    const g = gen({ name: 'integral of 1/t', t0: 1, tex: [['\\dot s_2', 's_3'], ['\\dot s_3', '-s_3^2']],
      roles: ['output: ln t', '1/t'], init0: [0, 1], rhs: s => [s[2], -s[2] * s[2]], minDim: 2, deg: 2 });
    const l = lim({ name: 'Newton', tex: [['\\dot s_2', 's_1 (s_3 + 1) - 1'], ['\\dot s_3', '(s_3 + 1)\\,\\big(1 - s_1 (s_3 + 1)\\big)']],
      roles: ['output', 'exp(−s₂) − 1'], initTex: 's(0) = (x,\\ 0,\\ 0)',
      rhs: s => { const w = s[2] + 1; return [s[0] * w - 1, w * (1 - s[0] * w)]; }, init: x => [x, 0, 0], dim: 3, minDim: 3, deg: 3,
      T: x => 30 + 2 * Math.abs(Math.log(x)),
      note: 'Newton\'s flow for eʸ = x is y′ = x e⁻ʸ − 1. s₃ holds e⁻ʸ − 1, so the field stays polynomial. The error shrinks like e⁻ᵗ.' });
    add({ id: 'ln', name: 'natural logarithm', texF: '\\ln x', f: Math.log, domain: [[0.05, 10]], gen: [g], lim: [l, clockify(g)] });
  }

  // y^5 + y = x
  {
    const g = gen({ name: 'inverse function', tex: [['\\dot s_2', 's_3'], ['\\dot s_3', '-20 s_2^3 s_3^3']],
      roles: ['output', 'slope 1/(5 s₂⁴ + 1)'], init0: [0, 1], rhs: s => [s[2], -20 * s[1] ** 3 * s[2] ** 3], minDim: 2, deg: 6 });
    const l = lim({ name: 'the equation as a flow', tex: [['\\dot s_2', 's_1 - s_2^5 - s_2']], roles: ['output'],
      initTex: 's(0) = (x,\\ 0)', rhs: s => [s[0] - s[1] ** 5 - s[1]], init: x => [x, 0], dim: 2, minDim: 2, deg: 5,
      T: () => 25, dt: 0.005,
      note: 'Rate 5y⁴ + 1, at least 1.' });
    add({ id: 'bring', name: 'Bring radical', texF: 'y:\\ y^5 + y = x', f: bring, domain: [[-10, 10]], gen: [g], lim: [l, clockify(g)],
      note: 'The root of y⁵ + y = x has no formula in radicals.' });
  }

  // Lambert W
  {
    const g = gen({ name: 'inverse function', tex: [['\\dot s_2', 's_3 s_4'], ['\\dot s_3', '-s_3^2 s_4'], ['\\dot s_4', '-s_3 s_4^3']],
      roles: ['output: W(t)', 'exp(−W)', '1/(1+W)'], init0: [0, 1, 1],
      rhs: s => [s[2] * s[3], -s[2] * s[2] * s[3], -s[2] * s[3] ** 3], minDim: 3, deg: 4 });
    const l = lim({ name: 'Newton', tex: [['\\dot s_2', 's_1 (s_3 + 1) - s_2'], ['\\dot s_3', '-(s_3 + 1)\\,\\big(s_1 (s_3 + 1) - s_2\\big)']],
      roles: ['output', 'exp(−s₂) − 1'], initTex: 's(0) = (x,\\ 0,\\ 0)',
      rhs: s => { const w = s[2] + 1, d = s[0] * w - s[1]; return [d, -w * d]; }, init: x => [x, 0, 0], dim: 3, minDim: 3, deg: 3, T: () => 40,
      note: 'Settles where s₂ = x e^(−s₂), that is s₂ e^(s₂) = x. Rate 1 + s₂.' });
    add({ id: 'lambertw', name: 'Lambert W', texF: 'W(x):\\ W e^{W} = x', f: lambertW, domain: [[-0.3, 6]], gen: [g], lim: [l, clockify(g)] });
  }

  // |x|
  {
    const l = lim({ name: 'quadratic', tex: [['\\dot s_2', 's_1^2 - s_2^2']], roles: ['output'], initTex: 's(0) = (x,\\ 0)',
      rhs: s => [s[0] * s[0] - s[1] * s[1]], init: x => [x, 0], dim: 2, minDim: 2, deg: 2,
      T: x => Math.min(400, 5 + 15 / Math.abs(x)),
      note: 's₂(t) = |x| tanh(|x| t). ReLU is (s₁ + s₂)/2.' });
    add({ id: 'abs', name: 'absolute value', texF: '|x|', f: Math.abs, domain: [[-2, 2]], gen: [], lim: [l],
      noGen: 'generated functions are smooth (analytic), and |x| has a corner at 0.' });
  }

  // sign
  {
    const l = lim({ name: 'two stable points', tex: [['\\dot s_2', 's_2 - s_2^3 + s_1 (1 - s_3)'], ['\\dot s_3', '1 - s_3']],
      roles: ['output', 'ramp 1 − e⁻ᵗ'], initTex: 's(0) = (x,\\ 0,\\ 0)',
      rhs: s => [s[1] - s[1] ** 3 + s[0] * (1 - s[2]), 1 - s[2]], init: x => [x, 0, 0], dim: 3, minDim: 1, deg: 3,
      T: x => Math.min(60, 20 + Math.log(1 / Math.abs(x))),
      note: 's₂ is pulled to +1 or −1. The input enters as a push x e⁻ᵗ that dies out; it sends s₂ to the side of the sign of x. Near x = 0 this takes time about ln(1/|x|).' });
    add({ id: 'sign', name: 'sign', texF: '\\operatorname{sign} x', f: Math.sign, domain: [[-1, 1]], gen: [], lim: [l],
      noGen: 'sign jumps at 0, and generated functions are smooth.' });
  }

  // Gamma
  {
    const l = lim({ name: 'Euler integral',
      tex: [['\\dot s_2', 's_4 + s_6'], ['\\dot s_3', '(1 - s_3)^2'], ['\\dot s_4', 's_4\\,\\big((s_1 - 1)(1 - s_3) - 1\\big)'], ['\\dot s_5', '1 - s_5'],
        ['\\dot s_6', 's_6\\,(1 - s_5 - s_1)']],
      roles: ['output: running integral', 't/(1+t)', 'integrand on [1, ∞)', '1 − e⁻ᵗ', 'integrand on (0, 1]'],
      initTex: 's(0) = (x,\\ 0,\\ 0,\\ e^{-1},\\ 0,\\ e^{-1})',
      rhs: s => { const [x, , r, q, E, h] = s; return [q + h, (1 - r) ** 2, q * ((x - 1) * (1 - r) - 1), 1 - E, h * (1 - E - x)]; },
      init: x => [x, 0, 0, E1, 0, E1], dim: 6, minDim: 6, deg: 3, T: x => 10 + 40 / Math.min(x, 1), dt: 0.02,
      note: 'Γ(x) is the integral of τ^(x−1) e^(−τ) over τ > 0. s₄ covers τ ≥ 1 and s₆ covers τ ≤ 1, and s₂ adds them up. Both start at the integrand value e⁻¹, where the two pieces meet.' });
    add({ id: 'gamma', name: 'Gamma', texF: '\\Gamma(x)', f: gamma, domain: [[0.3, 5]], gen: [], lim: [l],
      noGen: 'Hölder (1887) proved that Γ satisfies no polynomial differential equation.' });
  }

  const ODELIB = { functions: L, clockify, ref: { gamma, erf, bring, lambertW } };
  if (typeof module !== 'undefined' && module.exports) module.exports = ODELIB;
  else window.ODELIB = ODELIB;
})();
