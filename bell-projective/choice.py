# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact comparisons to two earlier witnesses and derivative certificates."""
from fractions import Fraction as Q
from math import comb
from direct import add, mul, scale
from rotations import sectors, build

N,A,B,C = sectors(build())
gain0 = add(scale(-7,B),scale(-1,C))
slope = scale(-2,B)


def change(p,v,a,b):
    # Coefficients of (a+by)^m p(v/(a+by)), m = allocated degree.
    m = len(p)-1
    return [sum(x*v**i*comb(m-i,j)*a**(m-i-j)*b**j
                for i,x in enumerate(p[:m+1-j])) for j in range(m+1)]


def derivative(p):
    # (p' N - p N')/z^2
    out = [0]*45
    for i,x in enumerate(p):
        for j,y in enumerate(N):
            out[i+j] += (i-j)*x*y
    assert not any(out[:3])
    return out[3:]


def optimum():
    assert gain0[3:5]==[512,-33280] and max(gain0[5:])<=0
    P,T = map(derivative,(gain0,slope))
    for p in (P,T):
        test = change([i*x for i,x in enumerate(p)],1,40,1)
        assert max(test)<=0 and test[0]<0
    for b,s in [(281,-1),(283,1)]:
        p = add(change(P,3,68+b,68),[0]+change(T,3,68+b,68))
        assert min(scale(s,p))>=0 and s*p[0]>0
    print("Stationary point bracket passed")


def y(f):
    l=(4*f-1)/3
    c=(1-l)/2
    return l/c+c/l-2


def value(p,x):
    return sum(c*x**i for i,c in enumerate(p))


def comparisons():
    n,g,s = [change(p,6,701,136) for p in (N,gain0,slope)]
    d = add(g,[0]+s)
    assert all(x>0 for x in d[:20]) and not any(d[20:])
    # Seven-Frames, Thm 2. Pad all to degree eight in its z.
    old = [[1,24,332,2928,17028,64704,124928,43008,4096],
           [0]*5+[1296,16324,50176,0],
           [0]*4+[6048,6112,452060,62976,0],
           [0]*3+[-512,13600,55952,18256,364032,0]]
    m,a,b,c=[change(p,1,128,128) for p in old]
    e=scale(-1,add(c,add(mul([7,2],b),mul([31,24,4],a))))
    diff=add(mul(d,m),scale(-2,mul(e,n)))
    assert min(diff)>=0 and diff[0]>0
    switch=add(mul(d,[183,52]),mul(n,[-108,54,24]))
    assert max(switch[:5])<0 and min(switch[5:])>0
    assert value(switch,y(Q('0.69607425')))<0<value(switch,y(Q('0.69607426')))
    print('Earlier perturbation gain more than doubled. Single crossing with real family.')
    for f in map(Q,['1/2','7/10','9/10','99/100']):
        x=y(f)
        ratio=value(d,x)*value(m,x)/(value(e,x)*value(n,x))
        print(f,'gain ratio',format(float(ratio),'.8g'))


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    optimum()
    comparisons()

