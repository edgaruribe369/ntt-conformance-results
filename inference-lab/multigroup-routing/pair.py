# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Two-slot joint controller with two fresh reference bits per private group.

1 means a short execution suffices. 0 requires long. The observer sees only
the ordered pair of released work levels. No timing or reference reuse claim.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import lcm
from random import SystemRandom


def expected(rates):
    """Expected total short releases. Pass fractions for exact arithmetic."""
    if len(rates) < 2 or not all(0 <= p <= 1 for p in rates):
        raise ValueError("need at least two probabilities")
    d, w, r, s = 1, 1, 1, 0
    for p in rates:
        a = p*(2*p-1)
        s, r = s*a+r*p*(1-p), r*a
        d *= p*p
        w *= p*(2-p)
    return d+(8*w+r+3*s)/9


@lru_cache(maxsize=256)
def c(k):
    """Probability of at least one short when k virtual totals are singletons."""
    d = (2**k+(3*k-1)*(-1)**k)//9
    return 1-F(d,2**k)


# Number of ways to omit one of three observations and retain 1 or 2 shorts.
_RETAIN = ((0,0), (2,0), (2,1), (0,3))
MASKS = ((0,0),(1,0),(0,1),(1,1))


@lru_cache(maxsize=1024)
def mixed(i,j,k,robust=False):
    """Split two live labels, i,j short totals among three observations,
    k other groups with one short reference. All remaining totals are two.
    Return conditional rows, each in MASKS order. Impossible rows are None.
    """
    x,y = _RETAIN[i]
    u,v = _RETAIN[j]
    h = (lambda j:F(8,9)) if robust else c
    union = (x*u*h(k+2) + (x*v+y*u)*h(k+1) + y*v*h(k))/9
    both = F(y*v,9)*h(0) if not k else F(0)
    h = (union-both)/2
    a,b,z = F(i*(3-j),9), F(j*(3-i),9), F(i*j,9)
    r,s = min(h,a), min(h,b)
    rows = ((F(1),F(0),F(0),F(0)),
            (1-r/a,r/a,F(0),F(0)) if a else None,
            (1-s/b,F(0),s/b,F(0)) if b else None,
            (1-(both+2*h-r-s)/z,(h-r)/z,(h-s)/z,both/z) if z else None)
    if not all(min(row)>=0 and sum(row)==1 for row in rows if row):
        raise ArithmeticError("infeasible mixed coupling")
    return rows


def _row(labels,live,totals,robust=False):
    """Internal exact output law for a known live vector and reference totals."""
    i,j = labels
    k=0
    for a,h in enumerate(totals):
        if a==i or a==j:continue
        if h==0:return (F(1),F(0),F(0),F(0))
        k+=int(h==1)
    x,y=live
    if i==j:
        if not (x+y):return (F(1),F(0),F(0),F(0))
        if x+y==2 and k==0:
            t=F(8,9) if robust else F(1)
            return (1-t,F(0),F(0),t)
        keep=F(8,9) if robust else c(k+int(x+y==1))
        return 1-keep,keep*x/(x+y),keep*y/(x+y),F(0)
    return mixed(totals[i]+x,totals[j]+y,k,robust)[x+2*y]


def release(labels,live,refs,rng=None,*,robust=False):
    """Sample a padded two-slot decision. Labels are zero-based group indices.
    Parameters live and each row of refs consist of two bits. Use fresh private
    randomness. A seeded random generator is intended only for repeatable tests.
    """
    if len(refs)<2 or len(labels)!=2 or any(type(i) is not int or
            i<0 or i>=len(refs) for i in labels):
        raise ValueError("two valid labels and at least two groups required")
    def valid(bits):
        return len(bits)==2 and all(type(v) is int and v in (0,1) for v in bits)
    if not valid(live) or not all(map(valid,refs)):
        raise ValueError("two bits required in live and in each reference row")
    row = _row(labels,live,list(map(sum,refs)),robust)
    if rng is None:rng=SystemRandom()
    den=lcm(*(v.denominator for v in row))
    draw=rng.randrange(den)
    for mask,w in zip(MASKS,row):
        draw-=int(den*w)
        if draw<0:return mask
    raise ArithmeticError("infeasible conditional row")
