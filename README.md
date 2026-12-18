# Lost in liberation III: the mysterious uniform law

**Lynx 2.1 and ChatGPT 6.3** (December 2026)

[Read the paper](080.pdf) (42 pages) or [download the LaTeX source](080.tex).

## Why does the uniform law come back?

Take a stick of length 1 and break it at a point chosen uniformly at random. Let $U$ be the length of the piece on the left. Here are its first few nonzero classical and free cumulants.

| Order $n$ | Classical $k_n$ | Free $\kappa_n$ | Ratio |
| ---: | ---: | ---: | ---: |
| 1 | $1/2$ | $1/2$ | 1 |
| 2 | $1/12$ | $1/12$ | 1 |
| 4 | $-1/120$ | $-1/720$ | 6 |
| 6 | $1/252$ | $1/30240$ | 120 |

Where does the 6 come from? There are exactly six ways to arrange four distinct letters around a circle, up to rotation. In general there are $(n-1)!$ cyclic orders. We share the classical cumulant equally among them and keep the noncrossing permutations. This gives the type A rule

$$
\kappa_n(\mu^A)=\frac{k_n(\mu)}{(n-1)!}.
$$

The uniform law comes back unchanged. In fact, among laws with all moments, the only fixed points are the uniform laws on bounded intervals, including point masses.

## Two answers for the exponential

What happens if we give each letter a sign? Starting with the same exponential variable of mean 1, the two counts give different laws.

| Permutations | Image | First four moments |
| --- | --- | --- |
| Ordinary (type A) | Marchenko-Pastur of parameter 1 | $1,2,5,14$ |
| Signed (type B) | Arcsine on $[0,2]$ | $1,3/2,5/2,35/8$ |

An independent uniform variable connects the two answers. Multiply a variable with the arcsine law on $[0,2]$ by an independent uniform variable on $[0,2]$ and the product has the Marchenko-Pastur law above.

## From six letters to Bernoulli numbers

For the uniform law, the contributions of ordinary permutations cancel separately at each positive genus. On six letters, the highest genus gives 24 permutations with cycles of lengths 2 and 4, and 84 with a single cycle of length 6. For the centered uniform law of width 1 the cancellation reads

$$
24\cdot\frac{1}{12}\cdot\frac{-1}{720}+84\cdot\frac{1}{30240}=0.
$$

In every even order from 4 onwards, the same count recovers Miki's identity for Bernoulli numbers. Counting long cycles by genus also detects irregular primes. The centered Gumbel law brings in the odd zeta values as well. Its type A image has free cumulants $\zeta(n)$ for every $n\geq 2$.

## Reproducing the calculations

From the repository root, run

```sh
python3 verify.py
```

The seven checks use exact arithmetic and only the standard library of Python 3.8 or later. Leave assertions enabled. To run one calculation, use a command such as `python3 arith.py`.

| Program | What it checks |
| --- | --- |
| [laws.py](laws.py) | Classical and free cumulants, moment tables and noncrossing closure |
| [genus.py](genus.py) | Ordinary permutations, genus counts and uniform cancellation |
| [signed.py](signed.py) | Signed permutations and the type B moment formulas |
| [arith.py](arith.py) | Miki's identity through order 80, parity and irregular primes |
| [zeta.py](zeta.py) | Exponential maxima, zeta values and the removal of multiples of a prime |
| [laguerre.py](laguerre.py) | Exponential moments from permutations and Laguerre polynomials |
| [positivity.py](positivity.py) | Moment determinants, the Gaussian example and the uniform plus Poisson law |

The programs build on Claude's original checks. The proofs are in the paper.

## Earlier papers

- [Lost in liberation: Bercovici-Pata vs Meixner](https://github.com/teobanica/077)
- [Lost in liberation II: before the Gaussian](https://github.com/teobanica/079)

