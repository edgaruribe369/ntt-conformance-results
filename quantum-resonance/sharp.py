"""Rational certificates for the paired-moment construction. Run with Python 3."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from fractions import Fraction as F
from math import prod, isqrt


def moment(x, weights, k):
    return sum(p*t**k for p, t in zip(weights, x))


def certificate(k, M, rare, c=F(1)):
    """Lagrange weights, moment equality and a lower bound at opposite phases."""
    assert k >= 4 and M > 0 and 0 < rare < F(1, k)
    r = F(2*M, 2*M+1)
    x = list(range(1, 2*k+2, 2))
    y = [r*t for t in x]
    p = [1-k*rare]+[rare]*k
    q = [sum(pi*prod((t-z)/(u-z) for z in y if z != u)
             for pi, t in zip(p, x)) for u in y]
    assert min(q) > 0
    for j in range(k+1):
        assert moment(x, p, j) == moment(y, q, j)
    R = moment(x, p, 2)
    var = moment(x, p, 4)/R**2-1
    d1sq, d2sq = 1/R, r*r/R
    def beta_upper(dsq):
        b = c*c*var/(16*dsq)
        scale = 10**12
        return F(1+isqrt(b.numerator*scale**2//b.denominator),scale)
    e1, e2 = beta_upper(d1sq), beta_upper(d2sq)
    bound = min(d1sq*(F(1,3)-e1)+d2sq*(F(1,6)-e2),
                d1sq*(F(1,6)-e1)+d2sq*(F(1,3)-e2))
    return q, R, var, bound


if __name__ == "__main__":
    for k in [4, 6, 10, 16, 24]:
        M = 10**(2*k+11)
        q, R, var, bound = certificate(k, M, F(1,10**(k+6)))
        print(k, M, "min weight", float(min(q)), "R", float(R),
              "variance", float(var), "gap floor", float(bound))
        assert bound > F(499,1000)

