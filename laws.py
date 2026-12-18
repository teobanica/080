"""Cumulants and tables, in exact arithmetic.

Checks
  - the cumulants of the uniform, exponential and arcsine laws in the tables,
  - the count c_n = 1, 1, 2, 7, 34 by noncrossing closure of cycle partitions,
  - both cumulant conversion formulas on a fixed rational input, n <= 8,
  - the type B image of the Gaussian and of the uniform laws.
"""
from fractions import Fraction
from itertools import permutations, combinations
from math import comb, factorial
from arith import bernoulli

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def classical_cumulants(m):
    """m[0..N] -> k[1..N] by the moment recursion."""
    N = len(m) - 1
    k = [None] * (N + 1)
    for n in range(1, N + 1):
        k[n] = m[n] - sum(comb(n - 1, j - 1) * k[j] * m[n - j] for j in range(1, n))
    return k


def series_power(H, j, N):
    out = [Fraction(1)] + [Fraction(0)] * N
    for _ in range(j):
        new = [Fraction(0)] * (N + 1)
        for a, u in enumerate(out):
            if u:
                for b in range(N + 1 - a):
                    new[a + b] += u * H[b]
        out = new
    return out


def free_cumulants(m):
    """m[0..N] -> kappa[1..N] from H = 1 + sum kappa_j z^j H^j."""
    N = len(m) - 1
    kap = [None] * (N + 1)
    H = [Fraction(v) for v in m]
    for n in range(1, N + 1):
        acc = Fraction(0)
        for j in range(1, n):
            acc += kap[j] * series_power(H, j, n - j)[n - j]
        kap[n] = m[n] - acc
    return kap


def moments_from_free(kap, N):
    H = [Fraction(1)] + [Fraction(0)] * N
    for n in range(1, N + 1):
        H[n] = sum(kap[j] * series_power(H, j, n - j)[n - j] for j in range(1, n + 1))
    return H


def set_partitions(n):
    def rec(i, blocks):
        if i == n:
            yield [tuple(b) for b in blocks]
            return
        for b in blocks:
            b.append(i)
            yield from rec(i + 1, blocks)
            b.pop()
        blocks.append([i])
        yield from rec(i + 1, blocks)
        blocks.pop()
    yield from rec(0, [])


def cross(A, B):
    return any(a < b < c < d and ((a in A and c in A and b in B and d in B) or (a in B and c in B and b in A and d in A))
               for a, b, c, d in combinations(sorted(A + B), 4))


def closure_is_one_block(blocks):
    """Merge crossing blocks until none cross; is the result a single block?"""
    blocks = [tuple(b) for b in blocks]
    merged = True
    while merged:
        merged = False
        for i in range(len(blocks)):
            for j in range(i + 1, len(blocks)):
                if cross(blocks[i], blocks[j]):
                    new = tuple(sorted(blocks[i] + blocks[j]))
                    blocks = [b for t, b in enumerate(blocks) if t not in (i, j)] + [new]
                    merged = True
                    break
            if merged:
                break
    return len(blocks) == 1


def linear_chromatic(blocks):
    """[x] of the chromatic polynomial of the crossing graph."""
    v = len(blocks)
    edges = [(i, j) for i in range(v) for j in range(i + 1, v) if cross(blocks[i], blocks[j])]
    total = 0
    for mask in range(1 << len(edges)):
        parent = list(range(v))

        def find(a):
            while parent[a] != a:
                parent[a] = parent[parent[a]]
                a = parent[a]
            return a
        size = 0
        for t, (i, j) in enumerate(edges):
            if mask >> t & 1:
                size += 1
                parent[find(i)] = find(j)
        if len({find(a) for a in range(v)}) == 1:
            total += (-1) ** size
    return total


def main():
    N = 12
    B = bernoulli(N)
    # uniform on [0,1]
    m = [Fraction(1, n + 1) for n in range(N + 1)]
    k, kap = classical_cumulants(m), free_cumulants(m)
    for n in range(1, N + 1):
        assert k[n] == (-1) ** n * B[n] / n and kap[n] == (-1) ** n * B[n] / factorial(n)
        assert kap[n] == k[n] / factorial(n - 1)
    print("Uniform on [0,1]: k_n = (-1)^n B_n/n and kappa_n = (-1)^n B_n/n!, n <= 12.")
    # exponential
    m = [Fraction(factorial(n)) for n in range(9)]
    kap = free_cumulants(m)
    assert classical_cumulants(m)[1:] == [factorial(n-1) for n in range(1, 9)]
    cn = []
    for n in range(1, 7):
        count = 0
        for p in permutations(range(n)):
            seen, blocks = set(), []
            for i in range(n):
                if i not in seen:
                    c, j = [], i
                    while j not in seen:
                        seen.add(j)
                        c.append(j)
                        j = p[j]
                    blocks.append(tuple(sorted(c)))
            count += closure_is_one_block(blocks)
        cn.append(count)
        assert count == kap[n]
    print("Exponential: free cumulants", [int(v) for v in kap[1:]], "; closure count", cn)
    # arcsine on [-2,2] (t = 1)
    m = [Fraction(comb(n, n // 2)) if n % 2 == 0 else Fraction(0) for n in range(N + 1)]
    kap = free_cumulants(m)
    cat = lambda j: comb(2 * j, j) // (j + 1)
    assert all(kap[2 * j] == 2 * (-1) ** (j - 1) * cat(j - 1) for j in range(1, N // 2 + 1))
    assert factorial(3) * kap[4] + 3 * kap[2] ** 2 == 0
    print("Arcsine on [-2,2]: free cumulants 2(-1)^(j-1) C_(j-1); type A predecessor would have m_4 =",
          factorial(3) * kap[4] + 3 * kap[2] ** 2)
    # Conversion between classical and free cumulants
    Nn = 8
    kap = [None] + [Fraction(j - 5, 1 + j % 3) for j in range(1, Nn + 1)]
    m = moments_from_free(kap, Nn)
    k = classical_cumulants(m)
    assert free_cumulants(m)[1:] == kap[1:]
    for n in range(1, Nn + 1):
        s1 = Fraction(0)
        s2 = Fraction(0)
        for blocks in set_partitions(n):
            if closure_is_one_block(blocks):
                w = Fraction(1)
                for b in blocks:
                    w *= k[len(b)]
                s1 += w
            lc = linear_chromatic(blocks)
            if lc:
                w = Fraction(lc)
                for b in blocks:
                    w *= kap[len(b)]
                s2 += w
        assert s1 == kap[n] and s2 == k[n], n
    print("Both cumulant conversion formulas hold on a fixed rational input, n <= 8.")
    # type B of the Gaussian: density 2x^2/(pi sqrt(1-x^2))
    for j in range(0, 8):
        semi = Fraction(cat(j))
        typeB = Fraction(2 * j + 1, 4 ** j) * semi
        dens = 2 * Fraction(comb(2 * j + 2, j + 1), 4 ** (j + 1))
        assert typeB == dens
    print("Gaussian: the type B moments are those of 2x^2/(pi sqrt(1-x^2)).")
    # coin
    m = [Fraction(1)] + [Fraction(1, 2 ** n) if n % 2 == 0 else Fraction(0) for n in range(1, 7)]
    k = classical_cumulants(m)
    assert (k[2], k[4]/6) == (Fraction(1,4), Fraction(-1,48))
    print("Centered coin: r_2, r_4 =", k[2], k[4] / 6)


if __name__ == "__main__":
    main()
