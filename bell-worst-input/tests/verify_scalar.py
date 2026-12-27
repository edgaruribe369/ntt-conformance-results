"""Validate the ellipse solution by an independent concave one-mass search."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import sqrt
from random import Random


def minimum(count, r, s):
    correct_zero = 1-(count-1)*r/count
    correct_one = 1-(count-1)*s/count
    coherence = (sqrt((1-r)*s)+sqrt(r*(1-s)))/sqrt(count)
    curvature = correct_zero+correct_one-2*coherence
    if curvature <= 5e-16:
        z = .5
    else:
        z = min(1., max(0., (correct_zero-coherence)/curvature))
    value = correct_zero*(1-z)**2+correct_one*z*z+2*coherence*z*(1-z)
    return value, z


def solve(count, cap_zero, cap_one):
    """Return endpoint masses and the support value of the ellipse arcs."""
    swap = cap_one < cap_zero
    r_cap, s_cap = sorted((cap_zero, cap_one))
    plateau = 1/(count+1)
    if r_cap >= plateau:
        return plateau, plateau, (1+1/count)/2
    r = r_cap
    a, b = sqrt(1-r), sqrt(r/count)
    t = (a*b+sqrt(a*a-(1-b*b)/count))/(1-b*b)
    s = min(s_cap, 1/(1+count*t*t))
    if s == s_cap:
        t = (a-sqrt(s/count))/(sqrt(1-s)-b)
    value = (a+b*t)**2/(1+t*t)
    return (s, r, value) if swap else (r, s, value)


def ternary_maximize(function, upper):
    lo, hi = 0., upper
    for _ in range(58):
        left = (2*lo+hi)/3
        right = (lo+2*hi)/3
        if function(left) < function(right):
            lo = left
        else:
            hi = right
    return max(function((lo+hi)/2), function(0.), function(upper))


def main():
    rng = Random(461)
    samples = [(0.,0.),(0.,1.),(1.,0.),(.02,.16),(.02,.5),(1.,1.)]
    samples.extend((rng.random(),rng.random()) for _ in range(64))
    maximum_error = 0.
    for count in range(2,16):
        for r_cap, s_cap in samples:
            r,s,value = solve(count,r_cap,s_cap)
            actual,_ = minimum(count,r,s)
            ref = ternary_maximize(lambda x: ternary_maximize(
                lambda y: minimum(count,x,y)[0],s_cap),r_cap)
            maximum_error = max(maximum_error, abs(value-ref))
            if not (r <= r_cap and s <= s_cap):
                raise ArithmeticError("Endpoint masses violate a cap")
            if abs(actual-value) > 3e-13 or abs(ref-value) > 5e-13:
                raise ArithmeticError((count,r_cap,s_cap,actual,ref,value))
    print(f"{14*len(samples)} nested searches matched, largest discrepancy {maximum_error:.3g}")


if __name__ == "__main__":
    main()
