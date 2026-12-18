"""Arithmetic of the uniform cancellation.

Exact.  Uses Stanley's formula, checked by brute force in genus.py, to reach
larger orders.  Checks
  - the uniform cancellation at each genus for n <= 18, summing over cycle types,
  - The coefficient identity and the Stirling interpretation,
  - Miki's identity for even n <= 80,
  - the parity statement for 2m <= 24,
  - The prime congruence for primes p <= 43, and its translation: with Zagier's
    count it says that p^2 divides c(p,k) for even k, 2 <= k <= p-3,
    which for k = 2 is Wolstenholme's theorem.
  - Glaisher's congruence by genus and the irregularity of 37.
"""
from fractions import Fraction
from math import comb, factorial
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def bernoulli(N):
    B = [Fraction(0)] * (N + 1)
    B[0] = Fraction(1)
    for m in range(1, N + 1):
        B[m] = -sum(comb(m + 1, k) * B[k] for k in range(m)) / (m + 1)
    return B


def padd(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]


def pmul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        if u:
            for j, v in enumerate(b):
                out[i + j] += u * v
    return out


@lru_cache(maxsize=None)
def binom_poly(e, k):
    """C(x+e,k) as a list of coefficients in x."""
    p = [Fraction(1)]
    for i in range(k):
        p = pmul(p, [Fraction(e - i), Fraction(1)])
    return tuple(Fraction(c, factorial(k)) for c in p)


def partitions(n, largest=None, allowed=None):
    if largest is None:
        largest = n
    if n == 0:
        yield ()
        return
    for j in range(min(n, largest), 0, -1):
        if allowed is None or j in allowed:
            for rest in partitions(n - j, j, allowed):
                yield (j,) + rest


def stanley(lam, n):
    """sum over sigma of type lam of x^#(sigma^-1 gamma), coefficients in x."""
    z = 1
    powers = {0: 1}
    for j in set(lam):
        m = lam.count(j)
        z *= j ** m * factorial(m)
        new = {}
        for e, c in powers.items():
            for i in range(m + 1):
                key = e + i * j
                new[key] = new.get(key, 0) + c * comb(m, i) * (-1) ** (m - i)
        powers = new
    poly = [Fraction(0)]
    for e, c in powers.items():
        if c:
            poly = padd(poly, [c * u for u in binom_poly(e, n + 1)])
    return [Fraction(u * factorial(n), z) for u in poly]


def stirling_first(n):
    c = [[0] * (n + 1) for _ in range(n + 1)]
    c[0][0] = 1
    for k in range(1, n + 1):
        for l in range(1, k + 1):
            c[k][l] = c[k - 1][l - 1] + (k - 1) * c[k - 1][l]
    return c


def main():
    B = bernoulli(80)
    r = [None] + [(-1) ** j * B[j] / factorial(j) for j in range(1, 19)]   # uniform on [0,1]

    # uniform cancellation, all cycle types
    for n in range(1, 19):
        P = [Fraction(0)] * (n + 2)
        for lam in partitions(n):
            wt = Fraction(1)
            for j in lam:
                wt *= r[j]
            s = stanley(lam, n)
            for t, c in enumerate(s):
                if c:
                    P[t + len(lam)] += wt * c
        want = [Fraction(0)] * (n + 2)
        want[n + 1] = Fraction(1, n + 1)
        assert P == want, n
    print("Uniform law on [0,1]: P_n(x) = x^(n+1)/(n+1) for n <= 18, summing over all cycle types.")

    # Coefficient identity: [z^(k-1)] e^(yz) D(z)^k = C(y+k-1,k-1), D = z/(1-e^-z)
    N = 14
    D = [(-1) ** j * B[j] / factorial(j) for j in range(N + 1)]
    c = stirling_first(N + 1)
    Dk = [Fraction(1)] + [Fraction(0)] * N
    for k in range(1, N + 1):
        Dk = pmul(Dk, D)[: N + 1]
        for l in range(1, k + 1):
            assert Dk[k - l] == Fraction(factorial(l - 1) * c[k][l], factorial(k - 1)), (k, l)
        # coefficient of z^(k-1) in e^(yz) D^k, as a polynomial in y
        poly = [Dk[k - 1 - i] / factorial(i) for i in range(k)]
        assert tuple(poly) == binom_poly(k - 1, k - 1), k
    print("The coefficient identity and [z^(k-l)] D^k = (l-1)! c(k,l)/(k-1)! hold for k <= 14.")

    # Miki
    for n in range(4, 82, 2):
        H = sum(Fraction(1, k) for k in range(1, n + 1))
        lhs = sum((comb(n, j) - 1) * B[j] * B[n - j] / (j * (n - j)) for j in range(2, n - 1, 2))
        assert lhs == -2 * H * B[n] / n, n
    print("Miki's identity holds in the stated form for even n <= 80.")

    # parity
    for m in range(1, 13):
        n = 2 * m
        allowed = {2 ** i for i in range(1, 6)}
        tot = [Fraction(0)] * (n + 2)
        for lam in partitions(n, None, allowed):
            s = stanley(lam, n)
            for t, cf in enumerate(s):
                if cf:
                    tot[t + len(lam)] += cf
        assert all(v.denominator == 1 for v in tot)
        counts = [int(tot[n + 1 - 2 * g]) for g in range(m)]
        assert counts[0] % 2 == 1 and all(v % 2 == 0 for v in counts[1:]), (n, counts)
        if n <= 8:
            print("   2m = %d, cycles of lengths 2, 4, 8, ...: counts by genus" % n, counts)
    print("The parity statement holds for 2m <= 24.")

    # primes
    primes = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43]
    c = stirling_first(44)
    for p in primes:
        n = p - 1
        s = stanley((n,), n)
        irregular = []
        for k in range(2, p - 2, 2):
            count = s[k]
            assert count.denominator == 1
            assert count == Fraction(2 * c[p][k], p * (p - 1))          # Zagier
            assert count % p == 0, (p, k)
            assert c[p][k] % (p * p) == 0
            g = (p - 1 - k)//2
            # C_g / p = -(2g+1) B_(2g) / (2g) modulo p.
            diff = count/p + Fraction(2*g+1, 2*g)*B[2*g]
            assert diff.denominator % p and diff.numerator % p == 0
            assert (count % (p*p) == 0) == (B[2*g].numerator % p == 0)
            if count % (p*p) == 0:
                irregular.append(g)
        if p == 37:
            assert B[32] == Fraction(-7709321041217, 510)
            assert irregular == [16]
            print("   36-cycles: the only positive genus with count divisible by 37^2 is 16.")
        else:
            assert irregular == []
        if p >= 5:
            harmonic = sum(Fraction(1, j) for j in range(1, p))
            assert c[p][2] == factorial(p - 1) * harmonic
            assert harmonic.numerator % (p*p) == 0
        if p == 7:
            print("   6-cycles by genus:", [int(s[6 - 2 * g]) for g in range(3)])
    print("The prime congruence holds for p <= 43; equivalently p^2 | c(p,k) for even k, 2 <= k <= p-3.")
    H = sum(Fraction(1, k) for k in range(1, 7))
    print("   p = 7: top genus count = 2 * 5! * H_6 / 7 =", 2 * factorial(5) * H / 7, ", H_6 =", H)


if __name__ == "__main__":
    main()
