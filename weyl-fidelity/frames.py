"""Small-dimension catalogue of commuting Weyl frames on m registers.
Each row gives X exponents followed by Z exponents, all modulo d.
"""
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
from itertools import product
from score import decomposition

def rem(a,monic,power):
    """Reduce coefficients in ascending order. 'monic' omits leading 1."""
    b=list(a)
    while len(b)>len(monic):
        lead=b.pop()
        start=len(b)-len(monic)
        for i,t in enumerate(monic):
            b[start+i]-=lead*t
    return tuple(x%power for x in b)

def modulus(p,m):
    for f in product(range(p),repeat=m):
        if all(any(rem(f+(1,),g,p)) for r in range(1,m//2+1)
               for g in product(range(p),repeat=r)):
            return f
    raise ArithmeticError('no irreducible polynomial found')

def local(p,h,m):
    f=modulus(p,m)
    one=(1,)+(0,)*(m-1)
    def shift(u,r):
        return rem((0,)*r+u,f,h)
    def vectors(x,z):
        # Coordinates of z in the dual pairing coeff_(m-1)(u*z).
        return tuple(shift(x,i)+tuple(shift(z,i+j)[-1] for j in range(m))
                     for i in range(m))
    for s in product(range(h),repeat=m):
        yield vectors(one,s)
    for t in product(range(0,h,p),repeat=m):
        yield vectors(t,one)

def frames(d,m):
    if type(m) is not int or m<1:
        raise ValueError('need positive m')
    parts=list(decomposition(d))
    idems=[(d//h)*pow(d//h,-1,h) for p,h in parts]
    for block in product(*(local(p,h,m) for p,h in parts)):
        yield tuple(tuple(sum(w*x for w,x in zip(idems,col))%d
                          for col in zip(*rows)) for rows in zip(*block))

if __name__=='__main__':
    import argparse
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('d',type=int)
    ap.add_argument('m',type=int)
    a=ap.parse_args()
    for idx,frame in enumerate(frames(a.d,a.m)):
        print(idx,frame)
