"""Exact half diamond distances for parallel uses at strength p=1/9.

Python 3.10+. All decisions, certificates and tabulated decimals use integers.
"""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from math import comb, isqrt
from typing import NamedTuple
import argparse

class Surd(NamedTuple):
    a: int
    b: int
    def times(self, x, y):
        return Surd(x*self.a+2*y*self.b, y*self.a+x*self.b)
    def sign(self):
        if self.a == self.b == 0:
            return 0
        if self.a*self.a > 2*self.b*self.b:
            return 1 if self.a>0 else -1
        return 1 if self.b>0 else -1

def floor_decimal(z, den, places=9):
    scale = 10**places
    a,b = z.a*scale,z.b*scale
    signed = isqrt(2*b*b) if b>=0 else -isqrt(2*b*b)-1
    q = (a+signed)//den
    return f'{q//scale}.{q%scale:0{places}d}'

def perpendicular(n):
    """Return D_n as (a+b sqrt(2))/12^n."""
    a=b=0
    for j in range(n+1):
        z=Surd(1,0)
        for i in range(n):
            z=z.times(3,1 if i<j else -1)
        if Surd(3**n-z.a,-z.b).sign()>0:
            a+=comb(n,j)*(3**n-z.a)
            b-=comb(n,j)*z.b
    return Surd(a*2**n,b*2**n)

def parallel(n):
    """Return optimized and fixed-flag distances, denominators 12^n."""
    pieces=[]
    fixed=0
    for k in range(n+1):
        x=0
        slope=2**n
        for j in range(k+1):
            y=5**j * 3**(n-k)
            volume=comb(n,k)*(y-x)
            pieces.append((slope,volume))
            fixed+=slope*comb(n,k)*max(0,min(y,3**n)-x)
            slope-=comb(k,j)*2**(n-k)
            x=y
        assert slope==0
    remaining=6**n
    overlap=0
    for slope,volume in sorted(pieces,reverse=True):
        take=min(volume,remaining)
        remaining-=take
        overlap+=take*slope
        if remaining==0:
            break
    assert remaining==0
    dual=slope*6**n+sum(max(0,s-slope)*v for s,v in pieces)
    assert dual==overlap and 0<=fixed<=overlap<=12**n
    return 12**n-overlap,12**n-fixed

def row(n):
    if n<1:
        raise ValueError("positive block count required")
    q=perpendicular(n)
    r,f=parallel(n)
    d=12**n
    gap=Surd(q.a-r,q.b)
    order={1:'parallel',-1:'perpendicular',0:'tie'}[gap.sign()]
    return (n,floor_decimal(Surd(r,0),d),floor_decimal(q,d),
            floor_decimal(Surd(f,0),d),order,r,q.a,q.b,f,d)

if __name__=='__main__':
    if not __debug__: raise SystemExit('Enable assertions')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--through',type=int,default=32,choices=range(1,129),metavar='1..128')
    args=parser.parse_args()
    print("n,parallel,perpendicular,parallel_fixed,smaller,parallel_num,perp_a,perp_b,fixed_num,den")
    for n in range(1,args.through+1):
        print(*row(n),sep=',')
