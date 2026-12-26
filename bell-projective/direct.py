# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Global 99999/100000 certificate for the fixed eight-factor family.

Domain y=h-1 >= 0, x=z(701+136y)/6 >= 0. Compare directly against
every x, including endpoints, without locating stationary points.
"""
from math import comb
from rotations import sectors, build


def mul(p,q):
    r=[0]*(len(p)+len(q)-1)
    for i,a in enumerate(p):
        for j,b in enumerate(q):
            r[i+j]+=a*b
    return r


def scale(v,p):
    return [v*a for a in p]


def add(p,q):
    return [(p[j] if j<len(p) else 0)+(q[j] if j<len(q) else 0)
            for j in range(max(len(p),len(q)))]


def power(n):
    return [comb(n,j)*701**(n-j)*136**j for j in range(n+1)]


def transform(row,a,b,c,d):
    # (c+d*u)^22 row((a+b*u)/(c+d*u))
    out=[0]*23
    for i,v in enumerate(row):
        for j in range(i+1):
            for k in range(23-i):
                out[j+k]+=v*comb(i,j)*a**(i-j)*b**j*comb(22-i,k)*c**(22-i-k)*d**k
    return out


def main():
    N,A,B,C=sectors(build())
    assert len(N)==len(B)==len(C)==23 and not any(A)
    n=[scale(v*6**i,power(22-i)) for i,v in enumerate(N)]
    g=[mul([-7*b-c,-2*b],scale(6**i,power(22-i))) for i,(b,c) in enumerate(zip(B,C))]
    n1,g1=[],[]
    for a,b in zip(n,g):
        n1=add(n1,a)
        g1=add(g1,b)
    assert min(g1)>=0 and g1[0]>0
    rows=[add(scale(100000,mul(g1,a)),scale(-99999,mul(n1,b))) for a,b in zip(n,g)]
    for interval in [(0,99,1,100),(99,1,100,1),(1,101,1,100),
                     (101,100,100,1),(100,1,1,0)]:
        mat=[transform(row,*interval) for row in zip(*rows)]
        assert all(min(row)>=0 for row in mat)
        assert mat[0][0]>0
        print(interval,sum(v>0 for row in mat for v in row),"positive coefficients")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
