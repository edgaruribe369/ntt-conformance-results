"""Certify the three signs near one million blocks at x = 1/1000.

All interval endpoints use integers with common denominator S. No
floating-point calls or numerical inverse CDFs enter the verification.
"""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from math import isqrt

S = 1 << 256
TAIL = S >> 71
FAIR = (1,2)
BIASED = (499,1000)


def up(a,b):
    return -(-a//b)


def law(n,p):
    """Enclose a central binomial slice without renormalizing away the tails."""
    a,b=p
    m=(n+1)*a//b
    radius=6*(isqrt(n)+1)+1
    first,last=max(0,m-radius),min(n,m+radius)
    # Weights relative to the mode, with outward rounding after each step.
    def side(steps):
        lo=hi=S
        for num,den in steps:
            lo=lo*num//den
            hi=up(hi*num,den)
            yield lo,hi

    vals=list(side((j*(b-a),(n-j+1)*a) for j in range(m,first,-1)))[::-1]
    vals.append((S,S))
    vals.extend(side(((n-j)*a,(j+1)*(b-a)) for j in range(m,last)))
    # The probability beyond 6 sqrt(n) is at most 2 exp(-72) < 2^-71.
    total_lo=sum(l for l,h in vals)
    total_hi=sum(h for l,h in vals)
    return first,[(l*(S-TAIL)//total_hi,up(h*S,total_lo)) for l,h in vals]


def equal(n):
    """Enclose TV using a dyadic approximation to sqrt(2) and a coupling."""
    t=1<<160
    p=(1000*t-isqrt(2*t*t),2000*t)
    def as_dict(prob):
        start,weights=law(n,prob)
        return dict(enumerate(weights,start))
    fair,biased=as_dict(FAIR),as_dict(p)
    lo=hi=0
    for j,(l,h) in biased.items():
        u,v=fair.get(j,(0,TAIL))
        lo+=max(0,l-v)
        hi+=max(0,h-u)
    delta=up(n*S,2000*t)
    return lo-delta,hi+TAIL+delta


def initial(n,p,q=None,j=None):
    """State (j, atom_lo, atom_hi, cdf_lo, cdf_hi) at a specified rank or q."""
    start,weights=law(n,p)
    l,h=0,TAIL
    for i,(a,b) in enumerate(weights,start):
        before=h
        l+=a
        h+=b
        if i==j or (q is not None and l>q):
            if q is not None:
                assert before<q<l
            return i,a,b,l,h
    raise ArithmeticError('Outside retained interval')


def step(k,p,state,q=None,rise=None):
    """Pass from k-1 to k trials at the same rank or one rank higher."""
    j,l,h,F,G=state
    a,b=p
    # CDF of the new row at j = old CDF minus p times old atom.
    f=F-up(a*h,b)
    g=G-a*l//b
    if rise is None:
        assert q is not None and (q<f or g<q)
        rise=g<q
    if rise:
        # F_k(j+1)-F_{k-1}(j) = p*(k-1-j)/(j+1) times old atom.
        den=b*(j+1)
        f=F+a*(k-1-j)*l//den
        g=G+up(a*(k-1-j)*h,den)
        num=k*a
        j+=1
    else:
        num=k*(b-a)
        den=b*(k-j)
    return j,num*l//den,up(num*h,den),f,g


def at(start,weights,q):
    """Truncated parallel objective and its slope at q/S."""
    fair=initial(start,FAIR,q=q)
    biased=initial(start,BIASED,j=fair[0])
    low=high=slo=shi=0
    for k,(u,v) in enumerate(weights,start):
        if k>start:
            old=fair[0]
            fair=step(k,FAIR,fair,q=q)
            biased=step(k,BIASED,biased,rise=fair[0]>old)
        j,l,h,F,G=fair
        i,a,b,B,C=biased
        assert i==j and G-l<q<F and l>0
        # L = biased atom divided by fair atom, and score B+(q-F)L-q.
        r=a*S//h
        s=up(b*S,l)
        lower=max(0,B-up((G-q)*s,S)-q)
        upper=C-(F-q)*r//S-q
        assert lower<=upper
        low+=u*lower
        high+=v*upper
        slo+=min(u*(r-S),v*(r-S))
        shi+=max(u*(s-S),v*(s-S))
    return low//S,up(high,S),slo//S,up(shi,S)


def parallel(n):
    """Slope signs bracket the maximum of the retained objective."""
    center={999999:239750299096915,1000000:239750299096915,1000001:239749859705644}[n]
    q=center*S//10**15
    eps=S//10**11
    start,weights=law(n,FAIR)
    lo,hi,dlo,dhi=at(start,weights,q-eps)
    _,_,_,right=at(start,weights,q+eps)
    assert dlo>0>right
    return lo,hi+up(2*eps*dhi,S)+TAIL


def fmt(num,places=15):
    scale=10**places
    sign='-' if num<0 else ''
    return f'{sign}{abs(num)//scale}.{abs(num)%scale:0{places}d}'


def main():
    if not __debug__:
        raise SystemExit('Enable assertions')
    print('n,P_low,P_high,Q_low,Q_high,scaled_gap_low,scaled_gap_high')
    for n in (999999,1000000,1000001):
        p,r=parallel(n)
        e,f=equal(n)
        g,h=n*(p-f),n*(r-e)
        assert p<=r and e<=f and g<=h
        assert (g>0 if n%2 else h<0)
        row=[n]
        for a,b in ((p,r),(e,f),(g,h)):
            row.extend([fmt(a*10**15//S),fmt(up(b*10**15,S))])
        print(*row,sep=',')


if __name__=='__main__':
    main()
