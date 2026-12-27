"""Check sparse exact-marginal compatibility certificates."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from collections import Counter
from math import floor, sqrt
from random import Random


def line_support(n, x, lo, hi):
    result = [0.]*(n+1)
    if hi == lo:
        result[lo] = 1.
    else:
        result[lo] = (hi-x)/(hi-lo)
        result[hi] = (x-lo)/(hi-lo)
    return result


def pair_of_neighbors(x, hi):
    low = min(floor(x),hi-1)
    return low, low+1


def moment(a):
    return sum(i*p for i,p in enumerate(a))


def average(a, f):
    return sum(p*f(i) for i,p in enumerate(a) if p)


def mix(a, b, t):
    return [(1-t)*p+t*q for p,q in zip(a,b)]


def solution(k, x, y):
    """k outputs, shifted input-zero mean x and input-one mean y."""
    l = k+1
    adj_a = line_support(l,x,*pair_of_neighbors(x,l))
    g = lambda m: (l-m)/m
    if x == l or y == 0:
        b = line_support(l,y,0,k)
        return 'zero',adj_a,b,0.,None
    low = (l-x)/average(adj_a,g)
    if y <= low+2e-15:
        scale = y/(l-x)
        b = [0.]+[scale*g(m)*adj_a[m] for m in range(1,l)]+[0.]
        b[0] = max(0.,1-sum(b))
        root = sqrt(scale)
        return 'positivity',adj_a,b,sqrt((l-x)*y),(lambda m: root*(l-m),lambda m: m/root)
    assert x <= k
    f = lambda m: m/(l-m)
    adj_b = line_support(l,x,*pair_of_neighbors(x,k))
    end_a = line_support(l,x,1,k)
    flo,fhi = average(adj_b,f),average(end_a,f)
    min_y,max_y = l-x/flo,l-x/fhi
    if min_y <= y <= max_y:
        t = (x/(l-y)-flo)/(fhi-flo) if fhi > flo else 0.
        a = mix(adj_b,end_a,t)
        scale = (l-y)/x
        b = [0.]+[scale*f(m)*a[m] for m in range(1,l)]+[0.]
        root = sqrt(scale)
        return 'reflected',a,b,sqrt(x*(l-y)),(lambda m: root*m,lambda m: (l-m)/root)
    ki,kj = pair_of_neighbors(x,k) if y < min_y else (1,k)
    a = line_support(l,x,ki,kj)
    b = line_support(l,y,ki,kj)
    assert min(a+b) >= -1e-12, (k,x,y,min_y,max_y,a,b,ki,kj)
    wi,wj = [sqrt(m*(l-m)) for m in (ki,kj)]
    c = wi*sqrt(max(0.,a[ki]*b[ki]))+wj*sqrt(max(0.,a[kj]*b[kj]))
    if min(a[ki],a[kj],b[ki],b[kj]) <= 1e-14:
        return 'corner',a,b,c,None
    u0,u1 = wi*sqrt(b[ki]/a[ki]),wj*sqrt(b[kj]/a[kj])
    v0,v1 = wi*sqrt(a[ki]/b[ki]),wj*sqrt(a[kj]/b[kj])
    def linear(d0,d1):
        return lambda m: d0+(d1-d0)*(m-ki)/(kj-ki)
    return ('adjacent' if y < min_y else 'extreme'),a,b,c,(linear(u0,u1),linear(v0,v1))


def verify(k,x,y):
    branch,a,b,c,dual = solution(k,x,y)
    l = k+1
    expected = sum(sqrt(max(0.,m*(l-m)*a[m]*b[m])) for m in range(1,l))
    assert abs(sum(a)-1)<1e-10 and abs(sum(b)-1)<1e-10, (k,x,y,branch)
    assert abs(moment(a)-x)<1e-10 and abs(moment(b)-y)<1e-10, (k,x,y,branch)
    assert min(a+b)>-1e-10 and abs(c-expected)<1e-9, (k,x,y,branch)
    if dual:
        u,v = dual
        for m in range(1,l):
            assert u(m)>-1e-9 and v(m)>-1e-9 and u(m)*v(m)>=m*(l-m)-1e-8, (k,x,y,m,branch)
        assert u(l)>-1e-9 and v(0)>-1e-9, (k,x,y,branch)
        assert abs((u(x)+v(y))/2-c)<1e-8, (k,x,y,branch)
    return branch


def main():
    random = Random(20261227)
    counts = Counter()
    for k in range(2,31):
        for _ in range(1500):
            x = 1+k*random.random()
            y = k*random.random()
            counts[verify(k,x,y)] += 1
        for i in range(0,9):
            for j in range(0,9):
                x,y=1+k*i/8,k*j/8
                counts[verify(k,x,y)] += 1
    print(f'{sum(counts.values())} analytic primal/dual region checks passed')
    print(dict(sorted(counts.items())))
    for _ in range(4096):
        p0,p1 = random.random(),random.random()
        _,_,_,score,_ = solution(2,1+2*(1-p0),2*p1)
        if 3*p0*p1 <= p0+p1:
            expected = p0*p1
        else:
            a,b=1-p0,1-p1
            expected=a+b-4*a*b+2*sqrt(a*b*(1-2*a)*(1-2*b))
        assert abs(score**2/4-expected)<1e-12,(p0,p1,score,expected)
    print('4096 two-output cases agree with the symmetric-extension test')
    for k in (82,83):
        _,_,_,score,_=solution(k,1+k/5,4*k/5)
        depth_check = score**2/k**2 >= 9/200
        print(f'k={k}: coherence ceiling² {score**2/k**2:.10f}; compatible {depth_check}')
        assert depth_check == (k == 82)


if __name__ == '__main__':
    main()
