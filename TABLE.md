| function | mode | variant | dim | min dim | degree | max rel. error | end time | error bound |
|---|---|---|---|---|---|---|---|---|
| exp | gen | linear | 2 | 1 | 1 | 3.4e-13 | t = x |  |
| exp | lim | clock (from generation) | 3 | 2 | 2 | 2.5e-9 | 26 | yes |
| sin | gen | harmonic oscillator | 3 | 2 | 1 | 4.4e-13 | t = x |  |
| sin | lim | clock (from generation) | 4 | 3 | 2 | 2.6e-8 | 27 | yes |
| tanh | gen | logistic | 2 | 1 | 2 | 1.9e-13 | t = x |  |
| tanh | lim | clock (from generation) | 3 | 2 | 3 | 1.9e-10 | 26 | yes |
| erf | gen | gaussian integral | 3 | 3 | 2 | 2.9e-13 | t = x |  |
| erf | lim | clock (from generation) | 5 | 4 | 3 | 2.0e-9 | 26 | yes |
| atan | gen | integral of 1/(1+t^2) | 3 | 3 | 3 | 2.5e-13 | t = x |  |
| atan | lim | clock (from generation) | 5 | 4 | 4 | 3.2e-8 | 27 | yes |
| inv1p | gen | quadratic decay | 2 | 1 | 2 | 1.2e-12 | t = x |  |
| inv1p | lim | linear relaxation | 2 | 2 | 2 | 1.4e-11 | 41 | yes |
| inv1p | lim | clock (from generation) | 3 | 2 | 3 | 6.7e-10 | 27 | yes |
| inv | gen | quadratic decay from t0 = 1 | 2 | 1 | 2 | 1.0e-11 | t = x |  |
| inv | lim | logistic (continuous Newton) | 2 | 2 | 3 | 6.3e-12 | 28 | yes |
| inv | lim | gradient flow | 2 | 2 | 3 | 1.4e-11 | 174 | yes |
| inv | lim | linear relaxation | 2 | 2 | 2 | 1.4e-11 | 66 | yes |
| inv | lim | clock (from generation) | 3 | 2 | 3 | 2.6e-10 | 26 | yes |
| sqrt | gen | from t0 = 1 | 3 | 2 | 3 | 1.8e-12 | t = x |  |
| sqrt | lim | Newton + inner reciprocal | 3 | 3 | 3 | 6.7e-14 | 30 | yes |
| sqrt | lim | quadratic (Newton x 2s) | 2 | 2 | 2 | 5.2e-15 | 33 | yes |
| sqrt | lim | gradient (Newton x 2s^2) | 2 | 2 | 3 | 9.7e-15 | 58 | yes |
| sqrt | lim | clock (from generation) | 4 | 3 | 4 | 7.5e-10 | 26 | yes |
| sqrt1p | gen | video system | 3 | 2 | 3 | 2.6e-14 | t = x |  |
| sqrt1p | lim | video system | 2 | 2 | 2 | 5.1e-15 | 25 | yes |
| sqrt1p | lim | clock (from generation) | 4 | 3 | 4 | 2.7e-8 | 27 | yes |
| ln | gen | integral of 1/t from t0 = 1 | 3 | 2 | 2 | 6.3e-13 | t = x |  |
| ln | lim | Newton on e^y = x | 3 | 3 | 3 | 2.9e-7 | 34 | yes |
| ln | lim | clock (from generation) | 4 | 3 | 3 | 2.7e-7 | 27 | yes |
| bring | gen | inverse-function ODE | 3 | 2 | 6 | 4.0e-13 | t = x |  |
| bring | lim | relaxation on the equation | 2 | 2 | 5 | 2.4e-15 | 25 | yes |
| bring | lim | clock (from generation) | 4 | 3 | 7 | 5.8e-7 | 27 | yes |
| lambertw | gen | inverse-function ODE | 4 | 3 | 4 | 9.0e-13 | t = x |  |
| lambertw | lim | Newton x (1+y) | 3 | 3 | 3 | 5.8e-8 | 40 |  |
| lambertw | lim | clock (from generation) | 5 | 4 | 5 | 4.5e-7 | 27 | yes |
| abs | lim | quadratic | 2 | 2 | 2 | 4.9e-15 | 400 | yes |
| abs | gen | none: Generated functions are analytic; |x| is not analytic at 0. |  |  |  |  |  |  |
| sign | lim | bistable | 2 | 1 | 3 | 2.8e-15 | 60 | yes |
| sign | gen | none: Not continuous, so not analytic. |  |  |  |  |  |  |
| gamma | lim | integral, split at tau = 1 | 6 | 6 | 3 | 5.6e-8 | 73 | yes |
| gamma | gen | none: Hoelder (1887): Gamma satisfies no algebraic differential equation, so no finite polynomial ODE generates it. |  |  |  |  |  |  |
