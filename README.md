# Computing with flows

An interactive simulator of polynomial ODEs that compute real functions y = f(x), in two modes:

- **Generation**: the input is time. The field and the starting point are fixed; read the output at t = x.
- **Limit**: the input is the initial state. The output is where the flow settles as t → ∞.

It covers 14 functions (exp, sin, tanh, erf, arctan, 1/(1+x), 1/x, √x, √(1+x), ln, the Bring radical, Lambert W, |x|, sign, Γ). Some have no generation form at all: |x| and sign are not analytic, and Γ satisfies no algebraic differential equation (Hölder 1887).

Every system follows one naming convention: s₁ is the input channel (t in generation, the constant x in the limit), s₂ is the output, and s₃…s_k are internal. Most limit systems also come with an error bound computed from the current state.

The page is static: open `index.html`, or visit the GitHub Pages site. Formulas are rendered with MathJax from a CDN.

## Files

- `index.html`: the simulator, including a "how it works" explanation.
- `library.js`: the equations. Each function has its generation and limit variants: the field, initial condition, TeX, variable roles, size, and error bound. It also works as a Node module.
- `verify.js`: simulates every system with RK4, checks the naming convention and that every bound holds, and writes `TABLE.md`. Run `node verify.js`.
- `TABLE.md`: dimensions, degrees and errors of every system.

## Sources

- C. Shannon, "Mathematical theory of the differential analyzer", J. Math. Phys. 20 (1941).
- D. Graça, J. F. Costa, "Analog computers and recursive functions over the reals", J. Complexity 19 (2003).
- O. Bournez, M. Campagnolo, D. Graça, E. Hainry, "Polynomial differential equations compute all real computable functions on computable compact intervals", J. Complexity 23 (2007).
- O. Bournez, D. Graça, A. Pouly, "Polynomial time corresponds to solutions of polynomial ordinary differential equations of polynomial length", JACM 64 (2017).
- O. Bournez, A. Pouly, "A universal ordinary differential equation", LMCS 16 (2020).
