"""Exact checks for the exponential law at intermediate genus weights."""
from fractions import Fraction
from math import comb, factorial
from arith import binom_poly, pmul
from genus import census

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def P(n):
    """Coefficients of the exponential polynomial P_n(x), lowest first."""
    coeff = [Fraction(0)] * (n+2)
    for k in range(1, n+2):
        f = factorial(n) * comb(2*k-2, k-1) * comb(n+k-1, n+1-k)
        for i, b in enumerate(binom_poly(0, k)):
            coeff[i] += f * b
    return coeff


def evaluate(coeff, x):
    return sum(c*x**i for i, c in enumerate(coeff))


def B_moments(h, N):
    b = [Fraction(1), Fraction(1)]
    for n in range(1, N):
        b.append(((2*n+1)*b[n] + h*h*n**3*b[n-1]) / (n+1))
    return b


def laguerre_square(j):
    """Polynomial L_j(x)^2."""
    L = [Fraction((-1)**i * comb(j, i), factorial(i)) for i in range(j+1)]
    return pmul(L, L)


def moment(poly, n):
    """Integral of x^n poly(x) exp(-x) on the positive half-line."""
    return sum(c*factorial(i+n) for i, c in enumerate(poly))


def main():
    polynomials = [P(n) for n in range(11)]
    assert polynomials[0] == [0, 1]
    for n in range(1, 8):
        brute = [0] * (n+2)
        for (lam, t), c in census(n).items():
            brute[len(lam)+t] += c
        assert brute == polynomials[n]
    print("Exponential genus polynomial agrees with permutations through n = 7.")

    squares = [laguerre_square(j) for j in range(5)]
    for N in range(1, 6):
        h = Fraction(1, 2*N-1)
        b = B_moments(h, 10)
        for n, p in enumerate(polynomials):
            avg = sum(moment(s, n) for s in squares[:N]) / N**(n+1)
            assert avg == evaluate(p, N) / N**(n+1)
            single = moment(squares[N-1], n)*h**n
            assert single == b[n] == (evaluate(p, N) - evaluate(p, N-1))*h**n
    print("Laguerre averages and individual squares verified for N <= 5, n <= 10.")


if __name__ == "__main__":
    main()
