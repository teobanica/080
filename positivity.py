"""Exact finite checks of positivity obstructions and a weighted arcsine formula."""
from fractions import Fraction as F
from math import comb, factorial, prod
from arith import bernoulli, pmul
from genus import census
from laws import moments_from_free
from laguerre import P, evaluate

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def hankel(m):
    """Leading Hankel determinants up to the first nonpositive pivot."""
    n = (len(m)+1)//2
    a = [[F(m[i+j]) for j in range(n)] for i in range(n)]
    dets = []
    det = F(1)
    for i in range(n):
        pivot = a[i][i]
        det *= pivot
        dets.append(det)
        if pivot <= 0:
            break
        for j in range(i+1, n):
            ratio = a[j][i]/pivot
            for k in range(i+1, n):
                a[j][k] -= ratio*a[i][k]
    return dets


def check_exponential():
    # Type A at selected h = 1/d with d nonintegral.
    cases = [(F(1, 2), 4), (F(11, 10), 8), (F(4, 3), 8), (F(3, 2), 8),
             (F(5, 2), 12), (F(7, 2), 15)]
    polys = [P(n) for n in range(29)]
    for d, size in cases:
        m = [evaluate(p, d)/d**(n+1) for n, p in enumerate(polys)]
        dets = hankel(m)
        assert len(dets) == size and dets[-1] < 0
        print("Exponential, h = %s: first negative type A determinant at size %d." % (1/d, size))


def check_hermite():
    # Integrate each Hermite square with x = sqrt(N) Z, Z standard normal.
    # D_N has total mass N. Compare with the coefficient formula for P_(2k).
    h = [[1], [0, 1]]
    for j in range(1, 8):
        new = [0] + h[j]
        for i, c in enumerate(h[j-1]):
            new[i] -= j*c
        h.append(new)
    total = [F(0)] * 15
    for N in range(1, 9):
        for i, c in enumerate(pmul(h[N-1], h[N-1])):
            total[i] += F(c, factorial(N-1))
        assert not any(total[1::2])
        for k in range(10):
            integrated = N**k * sum(total[i]*prod(range(1, 2*k+i, 2))
                                     for i in range(0, len(total), 2))
            coeff = sum(2**j*comb(k, j)*comb(N, j+1) for j in range(k+1))
            assert integrated == N**k*prod(range(1, 2*k, 2))*coeff
    print("Gaussian: Hermite densities verified through moment 18 for N = 1 to 8.")


def check_gaussian():
    # Only pairings contribute. Evaluate P_(2j)(2) and P_(2j)(1).
    m = [F(0)] * 17
    for j in range(9):
        pairings = prod(range(1, 2*j, 2))
        p2 = 2**(j+1) * (j+1) * pairings
        p1 = pairings
        if 1 <= j <= 4:
            terms = [(len(lam)+t, c) for (lam, t), c in census(2*j).items()
                     if set(lam) == {2}]
            assert sum(c for v, c in terms) == p1
            assert sum(c*2**v for v, c in terms) == p2
        m[2*j] = F(p2-p1, 3**(2*j))
    dets = hankel(m)
    assert len(dets) == 9 and dets[-1] < 0
    # q(x) = (x^4 - 6x^2 + 6)(x^4 - 3x^2 + 1).
    q = pmul([6, -6, 1], [1, -3, 1])
    square = sum(c*m[2*j] for j, c in enumerate(pmul(q, q)))
    assert square == -F(205619, 531441)
    print("Gaussian, h = 1/3: first negative type B determinant at size 9.")
    print("The proposed expectation of q(X)^2 is", square)


def check_uniform_poisson():
    # The moments of 2Y for type B are (n+1) times the type A moments.
    # The proposed measure for 2Y is arcsine, centered at 1+t with
    # radius 2 sqrt(t), multiplied by (x+1-t)/2.
    N = 12
    B = bernoulli(N)
    for t in (F(0), F(1, 4), F(1, 2), F(1), F(3, 2), F(2), F(4)):
        weights = [None] + [(-1)**n*B[n]/factorial(n) + t/factorial(n-1)
                            for n in range(1, N+1)]
        a = moments_from_free(weights, N)
        arcsine = [sum(comb(n, 2*j)*(1+t)**(n-2*j)*comb(2*j, j)*t**j
                       for j in range(n//2+1)) for n in range(N+2)]
        scaled = [(arcsine[n+1] + (1-t)*arcsine[n])/2 for n in range(N+1)]
        assert scaled == [(n+1)*a[n] for n in range(N+1)]
        assert scaled[2] - scaled[1]**2 == t*(2-t)
        if t == 2:
            # At zero variance the next principal determinant is still negative.
            assert scaled[3] != scaled[1]*scaled[2]
            assert -(scaled[3] - scaled[1]*scaled[2])**2 < 0
        elif t > 1:
            assert hankel(scaled)[-1] < 0
    print("Uniform plus Poisson: weighted arcsine moments verified through order 12.")


if __name__ == "__main__":
    check_exponential()
    check_hermite()
    check_gaussian()
    check_uniform_poisson()
