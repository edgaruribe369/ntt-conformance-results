"""Check uniform fleet limits by exhaustive enumeration over lifetimes."""
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from fleet_oracle import uniform
from math import gcd, ceil
from fractions import Fraction


def excess_bound(R,T,B):
    if B==T:
        return max(R,T)
    g=gcd(R,T)
    if B<g:
        b=B
    else:
        b=next((-j*R)%T for j in range(1,T//g) if (-j*R)%T<=B)
    return max(R,T,R+T-b)


def mean_bound(R,T,m):
    m=Fraction(m)
    return max(R,T,max(R*ceil(i*m/R)-(i-1)*T for i in range(1,R//gcd(R,T)+1)))


def check():
    count=0
    for R in range(1, 23):
        for T in range(1, 23):
            L=max(R,T)
            table=[(v,*uniform(R,T,v)) for v in range(L,R+T+1)]
            for B in range(1,T+1):
                for denom in [1,2,3]:
                    m=T-Fraction(B-1,denom)
                    bound=max(excess_bound(R,T,B),mean_bound(R,T,m))
                    assert [v for v,mu,p in table if p<=B and mu>=m] == list(range(bound,R+T+1))
                    count+=1
    print(count, 'joint fleet threshold tests passed')


if __name__=='__main__':
    check()
