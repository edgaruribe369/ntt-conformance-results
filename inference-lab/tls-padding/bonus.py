# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Full two-slot controller under a common unknown multiplicative shift.

The labels are zero-based group indices. Each live bit is short (1) or long
(0). Each group supplies two independent reference bits, fresh for this pair.
Only the two ordered work levels are visible in the model. Run
python3 -B bonus.py | cmp - bonus-results.json
from the published folder to reproduce the finite tests and fitted examples.
"""
import argparse,json
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb,lcm,prod
from pathlib import Path
from random import Random,SystemRandom

MASKS=((0,0),(1,0),(0,1),(1,1))


def require(ok,why):
    if not ok:raise ArithmeticError(why)


def keep(i,s,zeros,ones):
    """Probability of keeping one available short."""
    if zeros>int(s[i]==0):return F(0)
    k=ones-int(s[i]==1)
    if k==0:return F(1)
    if k==1:return F(1,2)
    return F(4-s[i],8)


def row(labels,live,s):
    i,j=labels
    z=s.count(0)
    n=s.count(1)
    a=live[0]*keep(i,s,z,n)
    b=live[1]*keep(j,s,z,n)
    both=F(0)
    if all(live):
        if i==j:
            both=F(z+n==int(s[i]<2))
        elif z+n==int(s[i]<2)+int(s[j]<2):
            both=F(s[i]*s[j],4)
    return 1-a-b+both,a-both,b-both,both


def release(labels,live,refs,rng=None):
    """Sample a padded pair. A seeded RNG is for reproducibility tests only."""
    if len(refs)<2 or len(labels)!=2 or any(type(i) is not int or
            i<0 or i>=len(refs) for i in labels):
        raise ValueError('two labels in range required')
    if any(len(r)!=2 or any(type(x) is not int or x not in (0,1) for x in r)
           for r in (live,*refs)):
        raise ValueError('two bits required per row')
    weights=row(labels,live,list(map(sum,refs)))
    d=lcm(*(v.denominator for v in weights))
    if rng is None:rng=SystemRandom()
    draw=rng.randrange(d)
    for y,p in zip(MASKS,weights):
        draw-=int(d*p)
        if draw<0:return y
    raise ArithmeticError('sampler')


def h(q):
    p,a,e=F(1),F(1),F(0)
    for r in q:
        e=r*e+(1-r)*p
        p*=r
        a*=2-r
    return (a+3*p+2*e)/4


def expected(q,c=1):
    """Mean number retained at live rates c q. Pass fractions for exactness."""
    return 2*c*prod(q)*h(q)


def diameter(laws):
    d=F(0)
    for event in range(1,8):
        v=[sum(r[i] for i in range(1,4) if event>>(i-1)&1) for r in laws]
        d=max(d,max(v)-min(v))
    return d


def formula(p,q):
    """All ordered label laws for arbitrary live rates p and references q."""
    h0=h(q)
    z=[v*prod(r for j,r in enumerate(q) if j!=i) for i,v in enumerate(p)]
    laws=[(1-h0*(u+v)+u*v,h0*u-u*v,h0*v-u*v,u*v) for u,v in product(z,repeat=2)]
    require(all(min(r)>=0 and sum(r)==1 for r in laws),'law')
    lo,hi=min(z),max(z)
    d=(hi-lo)*max(hi+lo,2*h0-hi-lo)
    bound=1-(1-max(abs(a-b) for a,b in zip(p,q)))**4
    require(d==diameter(laws) and d<=bound,'diameter')
    return laws,d,hi**2-lo**2


@lru_cache(None)
def coefficients(k):
    # Degree-one vertex values on the unit cube, raised to degree two
    # only in the live coordinate when checking acceptance coefficients.
    return max(1,F(2**k,4))


def check_rows(g,rng):
    groups=range(g)
    states=0
    for s in product(range(3),repeat=g):
        marginal=[]
        for i in groups:
            k=sum(r==1 for j,r in enumerate(s) if j!=i)
            a=F(s[i],2)
            elevated=a*coefficients(k)+(1-a)*coefficients(k+1)
            margin=elevated*prod(F(r,2) for j,r in enumerate(s) if j!=i)
            marginal.append(margin)
        for i,j in product(groups,repeat=2):
            if i==j:
                b=F(all(v==2 for l,v in enumerate(s) if l!=i))
            else:
                b=F(s[i]*s[j],4)*all(v==2 for l,v in enumerate(s) if l not in (i,j))
            for x in MASKS:
                a=row((i,j),x,s)
                require(min(a)>=0 and sum(a)==1,'row')
                require(a[1]+a[3]==x[0]*marginal[i] and a[2]+a[3]==x[1]*marginal[j]
                        and a[3]==x[0]*x[1]*b,'coefficient')
                refs=[(int(v>0),int(v>1)) for v in s]
                y=release((i,j),x,refs,rng)
                require(a[MASKS.index(y)]>0 and all(u<=v for u,v in zip(y,x)),'support')
                states+=1
    return states


def integrate(p,q):
    """Sum over live masks and reference totals directly for small examples."""
    g=len(p)
    rows=[]
    for labels in product(range(g),repeat=2):
        out=[F(0)]*4
        for s in product(range(3),repeat=g):
            ps=prod(comb(2,r)*t**r*(1-t)**(2-r) for t,r in zip(q,s))
            for x in MASKS:
                w=ps*prod(p[i] if v else 1-p[i] for i,v in zip(labels,x))
                for j,t in enumerate(row(labels,x,s)):out[j]+=w*t
        rows.append(tuple(out))
    return rows


def tests():
    rng=Random(20261222)
    grids={g:check_rows(g,rng) for g in range(2,6)}
    comparisons=aligned=0
    for g in (2,3,4):
        q=tuple(F(i+2,g+3) for i in range(g))
        for c in (F(0),F(2,3),F(1),1/max(q),None):
            p=tuple(c*t for t in q) if c is not None else q[::-1]
            laws,d,lb=formula(p,q)
            require(laws==integrate(p,q),'direct summation')
            if c is not None:
                require(d==0 and laws[0][1]+laws[0][2]+2*laws[0][3]==expected(q,c),
                        'shared drift')
                aligned+=1
            comparisons+=len(laws)
    checks=sharp=0
    for g in (2,3):
        rates=list(product([F(j,4) for j in range(5)],repeat=g))
        for p,q in product(rates,repeat=2):
            formula(p,q)
            checks+=1
    for g,d in product((2,3,5,10),[F(j,16) for j in range(17)]):
        q=(1-d,1)+(1,)*(g-2)
        p=(1,1-d)+(1,)*(g-2)
        require(formula(p,q)[1]==1-(1-d)**4,'sharpness')
        sharp+=1
    return dict(states_by_groups=grids,coefficient_checks=sum(grids.values()),
                sampler_calls=sum(grids.values()),integrated_ordered_masks=4*comparisons,
                aligned_examples=aligned,diameter_grid=checks,sharp_cases=sharp)


def fitted(src):
    data=json.loads(src.read_text())['by_seed_and_temperature']
    out={}
    for temp,seed in product(('1','2'),('17','41','79')):
        tables=data[seed][temp]
        p,q=([F(r[0],sum(r)) for r in tables[k]] for k in ('test','validation'))
        require(len(p)==len(q)==10,'group count')
        laws,d,lower=formula(p,q)
        _,base,_=formula(p,p)
        require(base==0,'test parity')
        v=dict(matched_heads=10-9*expected(p)/2,product_matched_heads=10-9*prod(p),
               h_test=h(p),h_validation=h(q),shifted_diameter=d,forced_lower_bound=lower)
        out[temp+'-'+seed]={**{k:round(float(z),12) for k,z in v.items()},
                            'attains_lower':d==lower}
    return out


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,default=Path(__file__).resolve().parent.parent/
                        'count-privacy'/'frequencies.json')
    print(json.dumps(dict(
        scope='Full two-slot controller. Exact rational tests before rounding. Matched costs use test rates throughout. Shifted laws use test live rates and validation reference rates. Fitted examples only.',
        tests=tests(),results=fitted(parser.parse_args().source)),indent=2))
