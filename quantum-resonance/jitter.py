#!/usr/bin/env python3
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Bernoulli length uncertainty with an observed final count.

The physical radii use c=1/5 at reference length 320 and do not change
with realized length. Each experiment is optimized separately at the
observed count. The score is the expectation of that conditional optimum.
A hidden count or a common optimization across lengths is a different model.

Let g_n = D_A(n)-D_B(n). For N=n+Bernoulli(p) the expected gap is
(1-p) g_n + p g_(n+1). Opposite nonzero signs yield a unique crossing
rho_n = |g_n|/(|g_n|+|g_(n+1)|). This expression increases in the first
absolute value and decreases in the second. Bounds are computed over
exact rational intervals. Decimal endpoints are rounded outward.

Copy alongside certify.py. Use Python 3.9 or newer. No input files.
"""
from fractions import Fraction as F
from certify import certify

REFERENCE = 320
# Approximate optimizing sizes times 10^14 obtained from finite.evaluate
# with c=sqrt(n/320)/5. The integer verifier checks the bracket for each.
HINTS = {
    318: (46842430446316, 46164650469858),
    319: (46020640193121, 46148228652384),
    320: (45957270528346, 46146311113573),
    321: (46023106930967, 46135241660779),
    322: (45274974278348, 46115541641883),
}


def gap(n):
    ha, hb = HINTS[n]
    a, b, u = certify(n, 1, 9, 1, ha, scale_n=REFERENCE)
    c, d, v = certify(n, 3, 13, 4, hb, scale_n=REFERENCE)
    return F(a,u)-F(d,v), F(b,u)-F(c,v)


def sign(interval):
    a, b = interval
    if b < a:
        raise ArithmeticError("reversed endpoints")
    if a > 0:
        return 1
    if b < 0:
        return -1
    raise ArithmeticError("unresolved sign")


def magnitude(interval):
    a, b = interval
    return (a,b) if sign(interval) == 1 else (-b,-a)


def crossing(x, y):
    if sign(x) == sign(y):
        raise ArithmeticError("crossing requires opposite endpoint signs")
    a, b = magnitude(x)
    c, d = magnitude(y)
    return a/(a+d), b/(b+c)


def expected(x, y, p):
    if not 0 <= p <= 1:
        raise ValueError("probability outside unit interval")
    return tuple((1-p)*u+p*v for u,v in zip(x,y))


def outward(interval, digits):
    scale = 10**digits
    a, b = interval
    lower = (a*scale)//1
    upper = -((-b*scale)//1)
    return F(lower,scale), F(upper,scale)


def decimal(x, digits):
    k = abs(x)*10**digits
    if k.denominator != 1:
        raise ArithmeticError("not on decimal grid")
    whole, frac = divmod(k.numerator, 10**digits)
    return ("-" if x<0 else "") + f"{whole}.{frac:0{digits}d}"


def show(interval, digits=15):
    return "[" + ", ".join(decimal(x,digits) for x in outward(interval,digits)) + "]"


def main():
    g = {n: gap(n) for n in HINTS}
    print("Fixed physical strengths, calibrated at n=320 with c=1/5.")
    print("Realized length, certified gap D_A - D_B")
    for n in g:
        if sign(g[n]) != (1 if n%2 else -1):
            raise ArithmeticError("failure of alternating sign")
        print(n, show(g[n]))
    lengths = range(318,322)
    roots = {}
    print("Nominal length, crossing probability, expected gap at p=1/2")
    for n in lengths:
        x, y = g[n], g[n+1]
        roots[n] = outward(crossing(x,y), 9)
        a, b = roots[n]
        if not (0 < a < b < 1 and sign(expected(x,y,a)) == sign(x)
                and sign(expected(x,y,b)) == sign(y)):
            raise ArithmeticError("decimal bounds fail direct endpoint check")
        half = expected(x,y,F(1,2))
        if sign(half) != -1:
            raise ArithmeticError("unresolved midpoint")
        print(n, show(roots[n],9), show(half))
    order = [319,321,318,320]
    if not all(roots[i][1] < roots[j][0] for i,j in zip(order,order[1:])):
        raise ArithmeticError("crossing order unresolved")
    print("Crossing order: rho_319 < rho_321 < rho_318 < rho_320.")
    left, right = roots[319], roots[320]
    print("Nominal 319 and 320 have opposite strict signs for p < rho_319 or p > rho_320.")
    print("Certified opposite signs on [0, " + decimal(left[0],9)
          + "] and [" + decimal(right[1],9) + ", 1].")
    print("Certified both negative on [" + decimal(left[1],9)
          + ", " + decimal(right[0],9) + "].")
    print("All four nominal gaps are negative on [" + decimal(roots[321][1],9)
          + ", " + decimal(roots[318][0],9) + "], including p=1/2.")


if __name__ == "__main__":
    main()
