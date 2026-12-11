"""Exact checks for the example of Theorem 1.3 and a numerical check of the
Poisson-geometric mixture identity used in the proof of Theorem 1.1.

Usage: python3 check_divergence.py
Standard library only. Runs in well under a minute and a few megabytes.
"""

from fractions import Fraction
import math


def a(j):
    return 4 ** j


def b_half(m):
    """1 if b_m = 1/2, that is m lies in [2a_j, 3a_j) for some odd j >= 1."""
    j = 1
    while 2 * a(j) <= m:
        if j % 2 == 1 and m < 3 * a(j):
            return 1
        j += 1
    return 0


def c(k):
    """f(T^k x) g(T^{2k} x) = e(2 b_k - b_{2k}) = (-1)^{2 b_{2k}}."""
    return -1 if b_half(2 * k) else 1


def check_phase_boundaries(last_j):
    top = 3 * a(last_j) + 2
    bnd = [m for m in range(0, top) if b_half(m + 1) != b_half(m)]
    want = []
    for j in range(1, last_j + 1, 2):
        want += [2 * a(j) - 1, 3 * a(j) - 1]
    assert bnd == want, (bnd, want)
    gaps = [bnd[i + 1] - bnd[i] for i in range(len(bnd) - 1)]
    for i, g in enumerate(gaps):
        j = 2 * (i // 2) + 1
        assert g == (a(j) if i % 2 == 0 else 29 * a(j)), (i, g)
    print("phase boundaries:", bnd)
    print("gaps:", gaps, "(a_j and 29 a_j for odd j)")


def check_signs(last_j):
    count = 0
    for j in range(1, last_j + 1):
        for k in range(a(j), 3 * a(j) // 2):
            assert c(k) == (-1) ** j, (j, k)
            count += 1
    print("c(k) = (-1)^j on I_j = [a_j, 3a_j/2) for j = 1..%d: %d values checked" % (last_j, count))


def check_additive_averages(last_j):
    # running sum of c(k) for k = 0..K-1, compared at K = a_j and K = 3a_j/2, j odd
    marks = {}
    for j in range(1, last_j + 1, 2):
        marks[a(j)] = ("a_j", j)
        marks[3 * a(j) // 2] = ("3a_j/2", j)
    top = max(marks)
    s = 0
    for k in range(0, top):
        s += c(k)
        if k + 1 in marks:
            name, j = marks[k + 1]
            avg = Fraction(s, k + 1)
            limit = Fraction(14, 15) if name == "a_j" else Fraction(13, 45)
            if name == "a_j":
                exact = 1 - Fraction(2 * (a(j) - 4), 30 * a(j))
            else:
                exact = 1 - Fraction(2 * ((a(j) - 4) + 15 * a(j)), 30) / Fraction(3 * a(j), 2)
            assert avg == exact, (name, j, avg, exact)
            print("j=%d K=%s=%d: additive average %s = %.6f (limit %s)"
                  % (j, name, k + 1, avg, float(avg), limit))


def omega_table(limit):
    om = bytearray(limit + 1)
    for p in range(2, limit + 1):
        if om[p]:
            continue
        q = p
        while q <= limit:
            for m in range(q, limit + 1, q):
                om[m] += 1
            q *= p
    return om


def check_omega_averages(limit):
    om = omega_table(limit)
    s = 0
    for n in range(1, limit + 1):
        s += c(om[n])
        if n & (n - 1) == 0 and n >= 2 ** 10:
            print("N=%d: Omega average %.6f" % (n, s / n))


def check_mixture(xs=(0.5, 0.9, 0.99), ks=(0, 1, 5, 20)):
    # int_0^inf e^{-l} l^k / k! * theta e^{-theta l} dl = (1 - x) x^k, theta = (1 - x)/x
    for x in xs:
        th = (1 - x) / x
        for k in ks:
            # substitute u = (1 + theta) l: integral = theta/(1+theta)^{k+1} * Gamma(k+1)/k!
            # check by direct quadrature on a fine grid
            top = 60.0 * (1 + k) / (1 + th) + 60.0
            n = 200000
            h = top / n
            tot = 0.0
            for i in range(n + 1):
                l = i * h
                w = 0.5 if i in (0, n) else 1.0
                tot += w * math.exp(-l * (1 + th) + k * math.log(l) - math.lgamma(k + 1)) if l > 0 else w * (1.0 if k == 0 else 0.0)
            tot *= th * h
            exact = (1 - x) * x ** k
            rel = abs(tot - exact) / exact
            assert rel < 1e-6, (x, k, tot, exact, rel)
            print("x=%.2f k=%2d: mixture %.6e, (1-x)x^k %.6e, relative error %.1e" % (x, k, tot, exact, rel))


if __name__ == "__main__":
    check_phase_boundaries(7)
    check_signs(7)
    check_additive_averages(9)
    check_omega_averages(1 << 20)
    check_mixture()
    print("All checks passed.")
