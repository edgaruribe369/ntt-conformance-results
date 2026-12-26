"""Exact arithmetic for the shared-probe example. Python standard library."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from fractions import Fraction as Q


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    v, n, u = Q(4, 5), Q(1, 5), Q(3, 25)
    a = 1-3*n
    masses = (a, n)
    ratios = (u/a, u/n)
    assert 0 < u <= min(masses)
    assert ratios == (Q(".3"), Q(".6"))
    # The scaled shared objective uses multiplicities 2 and 1.
    weights = tuple(5*x for x in masses)
    assert weights == (2, 1)
    base = 2*v
    end = [1+v*r for r in ratios]
    curvature = [base**2-h**2 for h in end]
    const = [v-r for r in ratios]
    slope = [1-v*r for r in ratios]
    assert curvature == [Q("1.0224"), Q(".3696")]
    assert const == [Q(".5"), Q(".2")]
    assert slope == [Q(".76"), Q(".52")]
    assert all(h >= v+r for h, r in zip(end, ratios))
    assert 0 < const[1]/slope[1] < const[0]/slope[0] < 1
    # Both outer pieces attain the same upper bound, by monotonicity.
    left = sum(w*(base+k) for w, k in zip(weights, const))
    right = sum(w*(h+b) for w, h, b in zip(weights, end, slope))
    derivative = sum(w*(b-p/h) for w, b, p, h in
                     zip(weights, slope, curvature, end))
    assert left == right == 6 and derivative > 0
    # On the middle piece use tangent lines to the square roots in t^2.
    intercept = sum(weights)*base + weights[0]*const[0]
    linear = weights[1]*slope[1]
    quadratic = sum(w*p for w, p in zip(weights, curvature))/(2*base)
    assert (intercept, linear, quadratic) == (Q("5.8"), Q(".52"), Q(".7545"))
    upper = intercept + linear**2/(4*quadratic)
    assert upper < 6
    matched = (a+n)*3*v/4
    separate = sum(x*max(2,3*v-r)/4 for x,r in zip(masses, ratios))
    shared = left/20
    assert (matched, separate, shared) == (Q(".36"), Q(".31"), Q(".30"))
    assert matched-shared == u/2
    print(f"Derivative at one {derivative}, middle upper bound {upper} < 6")
    print(f"Matched {matched}, separate {separate}, shared {shared}, gain {u/2}")


if __name__ == "__main__":
    main()
