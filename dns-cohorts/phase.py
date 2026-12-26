"""Steady hot-cache interval and simultaneous fetches, integer clock."""
# SPDX-License-Identifier: MIT
from fractions import Fraction
from math import gcd

def predict(R,T,V):
    """One initial request at each 0..T-1. Return exact interval and peak."""
    if any(type(x)!=int for x in (R,T,V)) or min(R,T)<1 or V<R:
        raise ValueError('need integer R,T >= 1 and V >= R')
    if T>V:
        q=V//R
        blocks,tail=divmod(T,q*R)
        return Fraction(q*R),blocks*R+min(R,tail)
    g=gcd(R,T)
    D=R+T-V
    if D<=g:
        return Fraction(T),max(1,D)
    peak=T
    for q in range(1,T//g+1):
        c=(-q*R)%T
        if 0<c<D:
            return Fraction(q*R,(q*R+c)//T),peak
        if c:
            peak=min(peak,c)
    raise AssertionError('missing return')

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    for name,label in [('R','publication interval'),('T','TTL'),('V','validity remaining at publication')]:
        parser.add_argument(name,type=int,help=label+' in ticks')
    args=parser.parse_args()
    try:
        mean,peak=predict(args.R,args.T,args.V)
    except ValueError as exc:
        parser.error(str(exc))
    print('mean ticks',mean,'peak',peak,'out of',args.T)
