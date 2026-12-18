"""Permutations by cycle type and genus.

Brute force over S_n, exact arithmetic.  Checks
  - Biane's test against the direct definition of a noncrossing permutation,
  - the table for 6 letters,
  - Stanley's formula in the coefficient form used in the paper,
  - P_n(x) = x^(n+1)/(n+1) for the uniform law on [0,1], by brute force,
  - the genus 1 cycle used in the converse,
  - the two counts used in the proof of Miki's identity.
"""
from fractions import Fraction
from itertools import permutations
from math import comb, factorial
from collections import defaultdict
from arith import bernoulli, stanley

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def cycles(p):
    n = len(p)
    seen = [False] * n
    out = []
    for i in range(n):
        if not seen[i]:
            c = []
            j = i
            while not seen[j]:
                seen[j] = True
                c.append(j)
                j = p[j]
            out.append(c)
    return out


def tau(p):
    """sigma^{-1} gamma, with gamma = (1 2 ... n), composed from right to left."""
    n = len(p)
    inv = [0] * n
    for i, v in enumerate(p):
        inv[v] = i
    return tuple(inv[(j + 1) % n] for j in range(n))


def noncrossing(p):
    """Direct definition: blocks do not cross, each cycle follows the circle."""
    cs = cycles(p)
    for c in cs:
        s = sorted(c)
        k = len(s)
        for i in range(k):
            if p[s[i]] != s[(i + 1) % k]:
                return False
    for a in range(len(cs)):
        for b in range(a + 1, len(cs)):
            A, B = set(cs[a]), set(cs[b])
            for i in A:
                for j in A:
                    if i < j and any(i < u < j for u in B) and any(u < i or u > j for u in B):
                        return False
    return True


def census(n):
    """dict (cycle type, #tau) -> count, and Biane test."""
    out = defaultdict(int)
    for p in permutations(range(n)):
        cs = cycles(p)
        lam = tuple(sorted(len(c) for c in cs))
        t = len(cycles(tau(p)))
        g2 = n + 1 - len(cs) - t
        assert g2 >= 0 and g2 % 2 == 0
        if n <= 7:
            assert (g2 == 0) == noncrossing(p)
        out[(lam, t)] += 1
    return out


def main():
    B = bernoulli(8)
    r = [None] + [(-1) ** j * B[j] / factorial(j) for j in range(1, 9)]  # uniform on [0,1]
    for n in range(1, 9):
        cen = census(n)
        # Stanley's formula
        types = sorted(set(l for l, _ in cen))
        for lam in types:
            brute = [cen.get((lam, t), 0) for t in range(n + 2)]
            assert brute == stanley(lam, n), (n, lam)
        # Uniform law. Entry i records the coefficient of x^i.
        P = [Fraction(0)] * (n + 2)
        for (lam, t), c in cen.items():
            wt = Fraction(1)
            for j in lam:
                wt *= r[j]
            P[len(lam) + t] += c * wt
        assert P == [0] * (n + 1) + [Fraction(1, n + 1)], n
        if n == 6:
            print("6 letters, counts by genus for the types (2,2,2), (2,4), (6):")
            for g in range(3):
                row = [cen.get((lam, 7 - 2 * g - len(lam)), 0) for lam in [(2, 2, 2), (2, 4), (6,)]]
                a, b, c = Fraction(1, 12), Fraction(-1, 720), Fraction(1, 30240)
                print("  g =", g, row, " weight", row[0] * a ** 3 + row[1] * a * b + row[2] * c)
        if n >= 3:
            # the cycle (1 3 2 4 5 ... n) used in the converse
            order = [0, 2, 1] + list(range(3, n))
            p = [0] * n
            for i in range(n):
                p[order[i]] = order[(i + 1) % n]
            t = cycles(tau(tuple(p)))
            assert n + 1 - 1 - len(t) == 2 and sorted(len(c) for c in t)[-1] == 3
        if n % 2 == 0 and n >= 4:
            H = sum(Fraction(1, k) for k in range(1, n + 1))
            long = cen.get(((n,), 2), 0)
            assert long == 2 * factorial(n - 1) * H / (n + 1)
            for j in range(2, n - 1, 2):
                lam = tuple(sorted((j, n - j)))
                pair = cen.get((lam, 1), 0)
                ordered = pair * (2 if 2 * j == n else 1)  # first cycle distinguished
                assert ordered == Fraction(2 * factorial(n), (n + 1) * j * (n - j)) * (1 - Fraction(1, comb(n, j))), (n, j)
    print("Biane's test agrees with the direct definition for n <= 7.")
    print("Stanley's formula in coefficient form holds for all cycle types, n <= 8.")
    print("P_n(x) = x^(n+1)/(n+1) for the uniform law on [0,1], n <= 8, by brute force.")
    print("Counts for Miki's identity verified at n = 4, 6, 8.")


if __name__ == "__main__":
    main()
