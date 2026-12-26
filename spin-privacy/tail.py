"""Rational certificates for the analytic comparison at n >= 2100."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from fractions import Fraction as F
from math import factorial


def log_bounds(u):
    """Enclose log(u) by the atanh series with a geometric tail."""
    assert u > 0
    x = (u - 1) / (u + 1)
    center = 2 * sum(x**k / k for k in range(1, 41, 2))
    radius = 2 * abs(x)**41 / (41 * (1 - x*x))
    return center - radius, center + radius


def main():
    n = 2100
    lo, hi = F(".4714045207"), F(".4714045209")
    assert 0 < lo < hi < 1 and lo**2 < F(2, 9) < hi**2
    # t = -log(1-r) / log((1+r)/(1-r)), r = sqrt(2)/3.
    den_lo = log_bounds((1+lo)/(1-lo))[0]
    den_hi = log_bounds((1+hi)/(1-hi))[1]
    assert 0 < den_lo < den_hi
    t_lo = -log_bounds(1-lo)[1] / den_hi
    t_hi = -log_bounds(1-hi)[0] / den_lo
    z = F(".622743")
    assert F(".622742") < t_lo < t_hi < z

    # Binary KL to the fair law increases above 1/2.
    c_upper = z*log_bounds(2*z)[1] + (1-z)*log_bounds(2*(1-z))[1]
    assert c_upper < F(".030443")
    root5_hi = F("2.236068")
    assert root5_hi**2 > 5
    rate_lower = -log_bounds((9+root5_hi)/12)[1] / 2
    gap = F(".00244")
    assert rate_lower > F(".032887") and rate_lower - c_upper > gap

    # For either nearest type, KL derivative = logit(type) - logit(law).
    a, b = F(".622"), F(".624")
    assert a < t_lo - F(1, n) and t_hi + F(1, n) < b
    penalty = F(".6")
    assert log_bounds(a/(1-a))[0] - den_hi > -penalty
    assert log_bounds(b/(1-b))[1] < penalty

    # Chebyshev mass 3/4 over at most 2 sqrt(n)+1 integers gives
    # a modal mass >= 1/(3 sqrt(n)) as soon as sqrt(n) >= 4.
    assert n >= 16
    # exp(gap*n-penalty)/sqrt(n) increases from the cutoff onward.
    assert gap > F(1, 2*n)
    x = n*gap - penalty
    assert x > 0
    exp_lower = sum(x**k / factorial(k) for k in range(11))
    assert exp_lower**2 > F(9, 4)*n
    print("Rational tail bounds passed for all n >= 2100.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
