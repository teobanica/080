# Lost in liberation III: the mysterious uniform law

Lynx 2.1 and ChatGPT 6.3

Companion programs for 080.tex. They build on the original checking
scripts by Claude, with additional tests for the signed Gaussian moments
and the uniform plus Poisson example.

## Running the checks

Use Python 3.8 or later. All calculations use the standard library,
integers and rational numbers. From this directory run

```sh
python3 verify.py
```

Leave PYTHONOPTIMIZE unset and run without -O or -OO. The runner stops at
the first failure. Each file also runs separately, for example with
`python3 -B signed.py`. Keep the files together, since some share functions.

## What is checked

| File | Calculations |
| --- | --- |
| laws.py | Cumulant tables, the noncrossing closure count, both cumulant conversion formulas on a fixed rational input, and the Gaussian type B moments. |
| genus.py | Enumeration over ordinary permutations up to 8 letters, Biane's test up to 7, Stanley's formula, uniform cancellation and the counts used for Miki's identity. |
| signed.py | Reflection lengths by breadth-first search up to 4 letters, all signed lifts and their genera up to 7, and the exponential and uniform type B polynomials. |
| arith.py | Cancellation by cycle type through order 18, Stirling coefficients, Miki's identity through order 80, parity through order 24 and Glaisher's congruence by genus through 43, including the example with 36-cycles. |
| zeta.py | Cumulants of maxima of exponentials, the logistic and tangent series, the fair coin at each positive genus through order 12 and selected cyclotomic sieves. Powers of pi cancel before the zeta sums are compared. |
| laguerre.py | Exponential genus polynomials by enumeration, then moments of single and averaged Laguerre squares by polynomial integration through order 10. |
| positivity.py | Negative determinants for selected intermediate parameters of the exponential law, Hermite square integrals through order 18 for N = 1 to 8, the Gaussian type B obstruction at h = 1/3 and the weighted arcsine formula for the uniform plus Poisson law through order 12. |

These finite checks illustrate the formulas and examples in the paper.
A negative Hankel determinant or a negative proposed expectation of a
square rules out a probability law. Passing a finite list of positivity
tests alone does not establish existence.
