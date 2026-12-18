"""Signed permutations.

Brute force over the hyperoctahedral group W_n acting on 2n points.  Checks
  - reflection length = n - #positive cycles, by breadth first search (n <= 4),
  - the table for n = 2,
  - the covering lemma: n+1 noncrossing lifts, none above a crossing permutation,
  - the count 4^g C(v,2j+1) of lifts by genus,
  - B_n(h) for the exponential law against the 3 term recurrence,
  - B_n(h) for the uniform law on [0,1].
"""
from fractions import Fraction
from itertools import permutations, product
from math import comb, factorial
from collections import defaultdict, deque
from arith import bernoulli
from genus import cycles

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def lift(sigma, eps):
    """w(i) = eps_i sigma(i) as a permutation of 0..2n-1; i+n stands for -i."""
    n = len(sigma)
    w = [0] * (2 * n)
    for i in range(n):
        v = sigma[i]
        w[i] = v if eps[i] > 0 else v + n
        w[i + n] = v + n if eps[i] > 0 else v
    return tuple(w)


def positive_cycles(w):
    """Number of pairs of cycles exchanged by negation."""
    m = len(w)
    n = m // 2
    seen = [False] * m
    paired = 0
    for i in range(m):
        if not seen[i]:
            c = set()
            j = i
            while not seen[j]:
                seen[j] = True
                c.add(j)
                j = w[j]
            if (i + n) % m not in c:
                paired += 1
    return paired // 2


def compose(a, b):
    """a after b."""
    return tuple(a[b[i]] for i in range(len(b)))


def inverse(a):
    inv = [0] * len(a)
    for i, v in enumerate(a):
        inv[v] = i
    return tuple(inv)


def big_gamma(n):
    """(1 ... n -1 ... -n)."""
    g = [0] * (2 * n)
    for i in range(2 * n):
        g[i] = (i + 1) % (2 * n)
    return tuple(g)


def ncycles(p):
    seen = [False] * len(p)
    c = 0
    for i in range(len(p)):
        if not seen[i]:
            c += 1
            j = i
            while not seen[j]:
                seen[j] = True
                j = p[j]
    return c


def reflections(n):
    out = []
    ident = tuple(range(n))
    for i in range(n):
        e = [1] * n
        e[i] = -1
        out.append(lift(ident, e))
    for i in range(n):
        for j in range(i + 1, n):
            s = list(range(n))
            s[i], s[j] = j, i
            for sg in (1, -1):
                e = [1] * n
                e[i] = e[j] = sg
                out.append(lift(tuple(s), e))
    return out


def check_length(n):
    refl = reflections(n)
    start = tuple(range(2 * n))
    dist = {start: 0}
    queue = deque([start])
    while queue:
        u = queue.popleft()
        for r in refl:
            v = compose(r, u)
            if v not in dist:
                dist[v] = dist[u] + 1
                queue.append(v)
    assert len(dist) == 2 ** n * factorial(n)
    for u, d in dist.items():
        assert d == n - positive_cycles(u)


def main():
    for n in range(1, 5):
        check_length(n)
    print("Reflection length = n - #positive cycles, n <= 4.")
    table = {}
    B = bernoulli(7)
    weights = [(-1)**j * B[j] / factorial(j) for j in range(8)]
    # Coefficients in h^2, padded with zeroes.
    prev = curr = [Fraction(1)] + [Fraction(0)] * 7
    for n in range(1, 8):
        G = big_gamma(n)
        gam = tuple((i + 1) % n for i in range(n))
        Bexp = defaultdict(int)       # exponential: all weights 1
        Bunif = defaultdict(Fraction)
        for sigma in permutations(range(n)):
            inv = inverse(sigma)
            t = compose(inv, gam)
            v = ncycles(sigma) + ncycles(t)
            g = (n + 1 - v) // 2
            byg = defaultdict(int)
            for eps in product((1, -1), repeat=n):
                wl = lift(sigma, eps)
                a = n - positive_cycles(wl)
                b = n - positive_cycles(compose(inverse(wl), G))
                ex = a + b - n
                assert ex >= 0 and ex % 2 == 0
                byg[ex // 2] += 1
                if n == 2:
                    table.setdefault(sigma, []).append((a, b))
            for j in range(0, n + 2):
                want = 4 ** g * comb(v, 2 * j + 1)
                assert byg.get(g + j, 0) == want, (n, sigma)
            assert sum(byg.values()) == 2 ** n
            assert byg.get(0, 0) == (n + 1 if g == 0 else 0)
            wt = Fraction(1)
            for cycle in cycles(sigma):
                wt *= weights[len(cycle)]
            for gb, c in byg.items():
                Bexp[gb] += c
                Bunif[gb] += c * wt
        if n > 1:
            prev, curr = curr, [((2*n - 1)*curr[j] + ((n-1)**3*prev[j-1] if j else 0))/n
                                for j in range(8)]
        for j in range(8):
            assert Fraction(Bexp[j], 2**n) == curr[j], (n, j)
            # Integrate ((1+h(2x-1))/2)^n for 0 <= x <= 1.
            assert Bunif[j] == Fraction(comb(n, 2*j), 2*j+1), (n, j)
        if n <= 5:
            print("  B_%d(h) for the exponential, coefficients in h^2:" % n,
                  " ".join(str(a) for a in curr[:1+n//2]))
    print("Covering and lift counts verified through n = 7.")
    print("Exponential recurrence and uniform moments verified through n = 7.")
    print("Pairs of lengths at n = 2 for the sign choices ++, +-, -+, --:")
    for sigma, row in table.items():
        print("  ", sigma, row)


if __name__ == "__main__":
    main()
