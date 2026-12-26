#!/usr/bin/env python3
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Independent exact sign-word tests and untrimmed binomial checks."""
import math
import itertools
import numpy as np
from finite import evaluate, Q


def by_words(n, d, a, b, u=1, v=1):
    # All 2^n ordered label words, all 2^n sign words, integer arithmetic.
    # r1=a/d and r2=b/d. Weights for one sign word have denominator (2d)^n.
    totals = [0]*(2**n)
    fixed = 0
    fair = d**n
    for tagged in itertools.product(((a,u),(b,v)), repeat=n):
        labels = [r for r,p in tagged]
        weight = math.prod(p for r,p in tagged)
        scores = sorted((math.prod(d+s*r for s,r in zip(signs, labels))
                         for signs in itertools.product((-1,1),repeat=n)), reverse=True)
        for j, score in enumerate(scores):
            totals[j] += weight*(score-fair)
            fixed += weight*max(0,score-fair)
    best = sum(max(0,v) for v in totals)
    den = (2*d*(u+v))**n
    return best/den, fixed/den


def binomials(m, r):
    return np.array([math.comb(m,k)*((1+r)/2)**k*((1-r)/2)**(m-k)
                     for k in range(m+1)], dtype=Q)


def full(n, c, ratio, probability=Q(1)/2):
    # All k, all pairs of counts, no truncation. Maximize by bisection.
    r1 = Q(c)*np.sqrt(1/(n*(probability+(1-probability)*Q(ratio)**2)))
    r2 = r1*ratio
    rows = []
    fixed = Q(0)
    for k,w in enumerate(binomials(n,2*probability-1)):
        a = np.outer(binomials(k,Q(0)),binomials(n-k,Q(0))).ravel()
        b = np.outer(binomials(k,r1),binomials(n-k,r2)).ravel()
        order = np.argsort(b/a)[::-1]
        fixed += w*np.maximum(0,b-a).sum()
        rows.append((w,np.cumsum(a[order]),np.cumsum(b[order]),(b/a)[order]))
    lo, hi = Q(0), Q(1)
    for _ in range(56):
        z = (lo+hi)/2
        derivative = sum(w*(s[np.searchsorted(f,z)]-1) for w,f,g,s in rows)
        if derivative > 0:
            lo = z
        else:
            hi = z
    power = Q(0)
    for w,f,g,s in rows:
        j = np.searchsorted(f,z)
        power += w*(g[j]-(f[j]-z)*s[j])
    return power-z, fixed


def compare(actual, expected):
    diff = max(abs(x-y) for x,y in zip(actual,expected))
    if diff > 2e-13:
        raise AssertionError((actual,expected,diff))
    return diff


def main():
    errors = []
    for n in range(1,10):
        for a,b,d in [(1,1,7),(1,2,7),(1,3,7),(4,3,9)]:
            c = np.sqrt(Q(n)*(a*a+b*b)/2)/d
            errors.append(compare(evaluate(n,c,Q(b)/a)[1:],by_words(n,d,a,b)))
        a, b, d = 1, 2, 7
        c = np.sqrt(Q(n)*(4*a*a+b*b)/5)/d
        errors.append(compare(evaluate(n,c,Q(b)/a,w=Q(4)/5)[1:], by_words(n,d,a,b,4,1)))
    print(f"{len(errors)} integer word checks, max absolute discrepancy {max(errors):.3g}")
    full_errors, tail_errors = [], []
    for ratio in [Q(2),Q(3),np.sqrt(Q(2)),3+1/np.sqrt(Q(101)),3+4/np.sqrt(Q(101))]:
        for c in [Q('0.5'), Q(1), Q(2)]:
            full_errors.append(compare(evaluate(101,c,ratio)[1:],full(101,c,ratio)))
    alt = np.sqrt(Q(13)/3)
    p = Q(4)/5
    for n in [100,101,320]:
        full_errors.append(compare(evaluate(n,Q(1)/5,alt,w=p)[1:],full(n,Q(1)/5,alt,p)))
    print(f"{len(full_errors)} full binomial checks, max absolute discrepancy {max(full_errors):.3g}")
    for ratio in [Q(2),Q(3),np.sqrt(Q(2)),3+1/np.sqrt(Q(1601)),3+4/np.sqrt(Q(1601))]:
        tail_errors.append(compare(evaluate(1601,1,ratio)[1:],evaluate(1601,1,ratio,width=6.0)[1:]))
    for n in (1279,1280,1281):
        tail_errors.append(compare(evaluate(n,Q(1)/5,alt,w=p)[1:],
                                   evaluate(n,Q(1)/5,alt,width=6,w=p)[1:]))
    print(f"{len(tail_errors)} wider truncations, max absolute discrepancy {max(tail_errors):.3g}")


if __name__ == "__main__":
    main()
