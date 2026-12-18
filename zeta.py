"""Rational checks for zeta sums, cycle parity and cyclotomic sieves.

The variable in the logistic transform is divided by pi. This removes
the common pi^n in total degree n and permits exact checks.
"""
from fractions import Fraction
from math import comb, factorial
from arith import bernoulli, partitions, stanley, pmul
from laws import classical_cumulants

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def cyclotomic(N):
    """Coefficients of Phi_N by exact division of x^N - 1."""
    def divide(a, b):
        a = a[:]
        q = [0] * (len(a) - len(b) + 1)
        for i in range(len(q) - 1, -1, -1):
            q[i] = a[i + len(b) - 1] // b[-1]
            for j, c in enumerate(b):
                a[i + j] -= q[i] * c
        assert not any(a)
        return q
    phi = {}
    for n in range(1, N + 1):
        if N % n == 0:
            p = [-1] + [0] * (n - 1) + [1]
            for d in range(1, n):
                if n % d == 0:
                    p = divide(p, phi[d])
            phi[n] = p
    return phi[N]


def main():
    # The density of the largest of N independent exponentials has a
    # finite alternating expansion. Integrate each term against x^n.
    for N in range(1, 11):
        moments = [sum((-1)**(j-1)*comb(N, j)*Fraction(factorial(n), j**n)
                       for j in range(1, N+1)) for n in range(11)]
        k = classical_cumulants(moments)
        for n in range(1, 11):
            assert k[n] == factorial(n-1) * sum(Fraction(1, j**n) for j in range(1, N+1))
    print("Maximum of exponentials: harmonic cumulants through order 10, N <= 10.")

    # M_L(z/pi) = z/sin(z). Form the reciprocal series and its cumulants.
    B = bernoulli(16)
    zeta = {n: 2**(n-1)*abs(B[n])/factorial(n) for n in range(2, 17, 2)}
    D = [Fraction((-1)**(j//2), factorial(j+1)) if j % 2 == 0 else 0 for j in range(17)]
    L = [Fraction(1)]
    for j in range(1, 17):
        L.append(-sum(D[k]*L[j-k] for k in range(1, j+1)))
    k = classical_cumulants([factorial(n)*v for n, v in enumerate(L)])
    for n in range(1, 17):
        assert k[n] == 2*factorial(n-1)*zeta.get(n, 0)
    # M_L(z/pi) cos(z/2) = M_L(z/(2 pi)).
    cosine = [Fraction((-1)**(j//2), factorial(j)*2**j) if j % 2 == 0 else 0 for j in range(17)]
    assert pmul(L, cosine)[:17] == [x / 2**n for n, x in enumerate(L)]
    print("Logistic and tangent series verified through degree 16.")
    for m in range(2, 7):
        n = 2 * m
        even = [Fraction(0)] * (m + 1)
        odd = [Fraction(0)] * (m + 1)
        allowed = set(range(2, n + 1, 2))
        for lam in partitions(n, None, allowed):
            wt = Fraction(1)
            for j in lam:
                wt *= 2 * zeta[j]
            s = stanley(lam, n)
            for t, c in enumerate(s):
                if c:
                    g = (n + 1 - t - len(lam)) // 2
                    row = odd if len(lam) % 2 else even
                    row[g] += wt * c
        for g in range(1, m):
            assert even[g] == odd[g] > 0, (n, g)
        H = sum(Fraction(1, j) for j in range(1, n+1))
        lhs = sum((1 - Fraction(1, comb(n, j))) * zeta[j] * zeta[n-j] / (j * (n-j))
                  for j in range(2, n-1, 2))
        assert lhs == H*zeta[n]/n
    print("Fair coin at each positive genus and zeta form of Miki's identity through order 12.")
    for N in (4, 6, 9, 10, 12, 15, 30):
        phi = cyclotomic(N)
        deg = len(phi) - 1
        tot = sum(phi)
        primes = [p for p in range(2, N + 1) if N % p == 0 and all(p % q for q in range(2, p))]
        # formal law: mass phi[j]/tot at (j - deg/2)/N
        mom = [sum(Fraction(c, tot) * (Fraction(2 * j - deg, 2 * N)) ** a for j, c in enumerate(phi)) for a in range(13)]
        k = classical_cumulants(mom)
        for a in range(1, 13):
            want = Fraction(0)
            if a % 2 == 0:
                want = B[a] / a
                for p in primes:
                    want *= 1 - Fraction(1, p ** a)
            assert k[a] == want, (N, a)
        assert (min(phi) >= 0) == (len(primes) == 1)
        print("   N = %2d: Phi_N(1) = %d, masses %s" % (N, tot, phi if len(phi) < 10 else phi[:9] + ["..."]),
              "positive" if min(phi) >= 0 else "not positive")
    print("The formal law is Phi_N/Phi_N(1) on the grid of spacing 1/N.")


if __name__ == "__main__":
    main()
