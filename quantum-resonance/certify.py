#!/usr/bin/env python3
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Outward integer bounds for two moment-matched labelled experiments.

No imported data or floating-point operations. Quantile guesses are
untrusted hints. All rows and all sign counts are included.
"""
from bisect import bisect_right
from math import isqrt

BITS = 64
H = 1 << BITS
UNIT = H*H
BASE = 10**14
# Approximate optimizing fractions times BASE, rounded from contrast.csv.
HINTS = {
    319: (46020640193121, 46128372185511),
    320: (45957270528346, 46146311113573),
    321: (46023106930967, 46135247141649),
}


def factors(n, t, length):
    """Lower factors for r=sqrt(t/(125 n)). Indexed by count of pluses."""
    b = isqrt((t*UNIT)//(125*n))
    if not 0 < b+1 < H:
        raise ValueError("bias outside supported range")
    low, high = H-b-1, H+b
    arr = [[H]]
    for _ in range(length):
        prev = arr[-1]
        arr.append([prev[0]*low >> BITS] + [v*high >> BITS for v in prev])
    if arr[-1][0] <= 0:
        raise ArithmeticError("increase fixed point precision")
    return arr


def suffix(seq):
    out = [0]*(len(seq)+1)
    for i in reversed(range(len(seq))):
        out[i] = out[i+1]+seq[i]
    return out


def top(x, y, cx, tail, power, rank, hint):
    """Return sum of rank largest integer scores, one supporting score."""
    # For fixed x the retained y are a suffix since y is nondecreasing.
    low, high = x[0]*y[0], x[-1]*y[-1] if hint is None else hint
    # Bracket the score at rank, snapping each proposed endpoint to a
    # score actually present in the rectangle. Verify the result below.
    size = len(y)
    while low < high:
        mid = (low+high)//2
        above, before, after = 0, low, high
        for u, a in zip(x,cx):
            j = bisect_right(y,mid//u)
            above += a*tail[j]
            if j and u*y[j-1] > before:
                before = u*y[j-1]
            if j < size and u*y[j] < after:
                after = u*y[j]
        if above < rank:
            high = before
        else:
            low = after
    # Independent verification of threshold and exact fractional tie.
    above = equal = value = 0
    for u, a in zip(x,cx):
        j = bisect_right(y,high//u)
        l = bisect_right(y,(high-1)//u)
        above += a*tail[j]
        equal += a*(tail[l]-tail[j])
        value += a*u*power[j]
    if not above < rank <= above+equal:
        raise ArithmeticError("quantile equality failed")
    return value+(rank-above)*high, high, above+equal


def certify(n, t, u, weight, hint, scale_n=None):
    """Numerators and common denominator enclosing D_n."""
    if scale_n is None:
        scale_n = n
    a, b = factors(scale_n,t,n), factors(scale_n,u,n)
    bins = [[1]]
    for k in range(n):
        row = bins[-1]
        bins.append([1]+[x+y for x,y in zip(row,row[1:])]+[1])
    words = 1 << n
    left, right = (words*(hint-1000))//BASE, (words*(hint+1000))//BASE
    denominator = words*UNIT*(weight+1)**n
    value = loss = s_left = s_right = 0
    for k, ck in enumerate(bins[n]):
        x, y = a[k], b[n-k]
        cx, cy = bins[k], bins[n-k]
        if any(v>w for v,w in zip(y,y[1:])):
            raise ArithmeticError("unsorted second factor")
        tail = suffix(cy)
        power = suffix([v*m for v,m in zip(y,cy)])
        multiplicity = ck*weight**k
        deficit = words*UNIT - sum(v*m for v,m in zip(x,cx))*power[0]
        if deficit < 0:
            raise ArithmeticError("negative mass deficit")
        loss += multiplicity*deficit
        top_left, lam, last = top(x,y,cx,tail,power,left,None)
        mu = lam
        if right > last:
            _, mu, _ = top(x,y,cx,tail,power,right,lam)
        value += multiplicity*(top_left-left*UNIT)
        s_left += multiplicity*(lam-UNIT)
        s_right += multiplicity*(mu-UNIT)
    if not (0 < left < right < words and s_left >= 0 >= s_right):
        raise ArithmeticError("supporting slopes do not bracket optimum")
    return value, value+(right-left)*s_left+loss, denominator


def decimal(n,d,up=False):
    scale = 10**15
    z = -((-n*scale)//d) if up else (n*scale)//d
    return ("-" if z < 0 else "") + f"{abs(z)//scale}.{abs(z)%scale:015d}"


def bounds(lo,hi,den):
    return "["+decimal(lo,den)+", "+decimal(hi,den,True)+"]"


def run(hints, scale_n=None):
    for n,(ha,hb) in hints.items():
        a,b,p = certify(n,1,9,1,ha,scale_n)
        c,d,q = certify(n,3,13,4,hb,scale_n)
        low,high,den = a*q-d*p, b*q-c*p, p*q
        if not (high < 0 if n==320 else low > 0):
            raise ArithmeticError("sign unresolved")
        print(n, "A", bounds(a,b,p), "B", bounds(c,d,q), "A-B", bounds(low,high,den))


if __name__ == "__main__":
    print("Fixed c")
    run(HINTS)
    print("Fixed physical strengths at n=320 calibration")
    run({319: (46020640193121, 46148228652384),
         321: (46023106930967, 46135241660779)}, 320)
