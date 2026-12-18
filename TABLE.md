| function | mode | variant | variables | degree | max rel. error | end time |
|---|---|---|---|---|---|---|
| exp | gen | linear | 2 | 1 | 3.4e-13 | t = x |
| exp | lim | generation, run until t = x | 3 | 3 | 2.5e-9 | 26 |
| sin | gen | oscillator | 3 | 1 | 4.4e-13 | t = x |
| sin | lim | generation, run until t = x | 4 | 3 | 2.6e-8 | 27 |
| tanh | gen | logistic | 2 | 2 | 1.9e-13 | t = x |
| tanh | lim | generation, run until t = x | 3 | 4 | 1.9e-10 | 26 |
| erf | gen | integral of the Gaussian | 3 | 2 | 2.9e-13 | t = x |
| erf | lim | generation, run until t = x | 5 | 4 | 2.0e-9 | 26 |
| atan | gen | integral of 1/(1+t²) | 3 | 3 | 2.5e-13 | t = x |
| atan | lim | generation, run until t = x | 5 | 5 | 3.2e-8 | 27 |
| inv1p | gen | quadratic decay | 2 | 2 | 1.2e-12 | t = x |
| inv1p | lim | linear | 2 | 2 | 1.4e-11 | 41 |
| inv1p | lim | generation, run until t = x | 3 | 4 | 6.7e-10 | 27 |
| inv | gen | quadratic decay | 2 | 2 | 1.0e-11 | t = x |
| inv | lim | Newton + gradient | 2 | 3 | 1.6e-13 | 28 |
| inv | lim | gradient | 2 | 3 | 1.4e-11 | 174 |
| inv | lim | linear | 2 | 2 | 1.4e-11 | 66 |
| inv | lim | generation, run until t = x | 3 | 4 | 2.7e-10 | 26 |
| sqrt | gen | with helper 1/√t | 3 | 3 | 1.8e-12 | t = x |
| sqrt | lim | Newton | 3 | 3 | 5.0e-14 | 30 |
| sqrt | lim | quadratic | 2 | 2 | 5.2e-15 | 33 |
| sqrt | lim | gradient | 2 | 3 | 9.7e-15 | 58 |
| sqrt | lim | generation, run until t = x | 4 | 5 | 7.5e-10 | 26 |
| sqrt1p | gen | with helper 1/√(1+t) | 3 | 3 | 2.6e-14 | t = x |
| sqrt1p | lim | quadratic | 2 | 2 | 5.1e-15 | 25 |
| sqrt1p | lim | generation, run until t = x | 4 | 5 | 2.7e-8 | 27 |
| ln | gen | integral of 1/t | 3 | 2 | 6.3e-13 | t = x |
| ln | lim | Newton | 3 | 3 | 2.9e-7 | 34 |
| ln | lim | generation, run until t = x | 4 | 4 | 2.7e-7 | 27 |
| bring | gen | inverse function | 3 | 6 | 4.0e-13 | t = x |
| bring | lim | the equation as a flow | 2 | 5 | 2.4e-15 | 25 |
| bring | lim | generation, run until t = x | 4 | 8 | 5.8e-7 | 27 |
| lambertw | gen | inverse function | 4 | 4 | 9.0e-13 | t = x |
| lambertw | lim | Newton | 3 | 3 | 5.8e-8 | 40 |
| lambertw | lim | generation, run until t = x | 5 | 6 | 4.5e-7 | 27 |
| abs | lim | quadratic | 2 | 2 | 4.9e-15 | 400 |
| abs | gen | none: generated functions are smooth (analytic), and |x| has a corner at 0. |  |  |  |  |
| sign | lim | two stable points | 3 | 3 | 1.5e-9 | 60 |
| sign | gen | none: sign jumps at 0, and generated functions are smooth. |  |  |  |  |
| gamma | lim | Euler integral | 6 | 3 | 5.6e-8 | 73 |
| gamma | gen | none: Hölder (1887) proved that Γ satisfies no polynomial differential equation. |  |  |  |  |
