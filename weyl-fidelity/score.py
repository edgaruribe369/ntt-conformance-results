"""Exact postprocessing of conjugate Weyl measurements. No device access."""
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from fractions import Fraction as Q
from math import gcd

def decomposition(d):
    """Prime-power components of small laboratory dimensions."""
    if type(d) is not int or d<2:
        raise ValueError("require integer dimension d >= 2")
    p=2
    while p*p<=d:
        if d%p==0:
            h=1
            while d%p==0:
                h*=p
                d//=p
            yield p,h
        p+=1
    if d>1:
        yield d,d

def score(d,differences):
    """Return signed fidelity score and probability of rounding to one.
    Coordinates must use a free generating frame, with labels on Bob's
    side matched to the conjugates of Alice's eigenvectors.
    """
    y=tuple(differences)
    m=len(y)
    if not m or any(type(x) is not int for x in y):
        raise ValueError("supply a nonempty integer difference vector")
    components=list(decomposition(d))
    q=components[0][0]**m
    s=Q(1)
    for p,h in components:
        order=h//gcd(h,*y)
        if order>1:
            s*=Q(-p**m,order**(2*m))
    return s,(1+q*s)/(q+1)

if __name__=='__main__':
    from argparse import ArgumentParser
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('dimension',type=int)
    ap.add_argument('differences',nargs='+',type=int)
    a=ap.parse_args()
    try:
        s,prob=score(a.dimension,a.differences)
    except ValueError as exc:
        ap.error(str(exc))
    print('score',s,'probability of reporting one',prob)
