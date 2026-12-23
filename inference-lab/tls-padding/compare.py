# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Two-slot reference mismatch. Exact finite summation, rounded only for reporting.

Run python3 -B compare.py | cmp - compare-results.json from this folder.
For other trusted checkouts, set --controllers and --source.
"""
import argparse,json,sys
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb,prod,lcm
from pathlib import Path

HERE=Path(__file__).resolve().parent
T=F(8,9)
RULES=('full','balanced','full_8_9','product','mixed_product_8_9')
MASKS=((0,0),(1,0),(0,1),(1,1))


def require(ok,msg):
    if not ok:raise ArithmeticError(msg)


def mass(x,p):
    return p.numerator if x else p.denominator-p.numerator


def balanced_row(labels,x,bank,k):
    # An inactive zero is handled separately. A live slot displaces the
    # reference in that position under the balanced controller.
    groups=range(len(bank))
    sizes=tuple(labels.count(g) for g in groups)
    live=tuple(sum(v for h,v in zip(labels,x) if h==g) for g in groups)
    totals=tuple(sum(v if h==g else b for h,v,b in zip(labels,x,bank[g]))
                 for g in groups)
    if min(totals)==0:return (1,0,0,0)
    mins=tuple(sorted(totals+(1,)*k+(2,2))[:2])
    row=balanced.plan(sizes,totals,mins)[live]
    ans=[]
    for y in MASKS:
        if any(a>b for a,b in zip(y,x)):ans.append(0)
        else:
            v=tuple(sum(w for h,w in zip(labels,y) if h==g) for g in groups)
            ans.append(row[v]/prod(comb(a,b) for a,b in zip(live,v)))
    return ans


@lru_cache(None)
def table(labels,k):
    # Enumerate both active reference positions explicitly, in sorted group
    # order. Conditional on no inactive zero, k counts inactive singletons.
    rows=[]
    for x in MASKS:
        for bank in product(MASKS,repeat=len(set(labels))):
            totals=list(map(sum,bank))+[1]*k
            laws=[pair._row(labels,x,totals),balanced_row(labels,x,bank,k),
                  pair._row(labels,x,totals,robust=True)]
            require(all(sum(p)==1 and min(p)>=0 for p in laws),'conditional row')
            rows.append(tuple(v for p in laws for v in p[1:]))
    den=lcm(*(v.denominator for row in rows for v in row))
    return den,tuple(tuple(int(v*den) for v in col) for col in zip(*rows))


def integrate(p,q,i,j):
    active=sorted({i,j})
    labels=(active.index(i),active.index(j))
    w=[1]
    den=1
    for g,r in enumerate(q):
        den*=r.denominator**2
        if g in active:continue
        a,b=mass(1,r),mass(0,r)
        w=[s*a*a+t*2*a*b for s,t in zip(w+[0],[0]+w)]
    # The missing mass belongs to the all-long output. Compute the other
    # three probabilities for each rule, then recover the first by complement.
    den*=p[i].denominator*p[j].denominator
    u=[prod(mass(x,r) for x,r in zip(bits,(p[i],p[j]))) for bits in MASKS]
    v=[prod(mass(bit,q[g]) for g,row in zip(active,bank) for bit in row)
       for bank in product(MASKS,repeat=len(active))]
    inputs=[a*b for a in u for b in v]
    vals=[F(0)]*9
    for k,m in enumerate(w):
        if not m:continue
        d,cols=table(labels,k)
        for h,col in enumerate(cols):
            vals[h]+=F(m*sum(a*b for a,b in zip(inputs,col)),den*d)
    return [(1-sum(vals[h:h+3]),*vals[h:h+3]) for h in (0,3,6)]


def diameter(rows):
    # TV is the largest probability gap on any event. Complements give the
    # same gap, so only the seven nonempty events excluding mask 00 are needed.
    result=F(0)
    for event in range(1,8):
        v=[sum(r[i] for i in range(1,4) if event>>(i-1)&1) for r in rows]
        result=max(result,max(v)-min(v))
    return result


def laws(p,q):
    groups=range(len(p))
    z=[p[i]*prod(q[j] for j in groups if i!=j) for i in groups]
    a={key:[] for key in RULES}
    for i,j in product(groups,repeat=2):
        u,v=z[i],z[j]
        separate=((1-u)*(1-v),u*(1-v),(1-u)*v,u*v)
        mixture=(1-T+T*separate[0],*(T*x for x in separate[1:]))
        rows=integrate(p,q,i,j)+[separate,mixture]
        for key,row,t in zip(RULES,rows,(1,1,T,1,T)):
            require(min(row)>=0 and sum(row)==1,'ordered law')
            require(row[3]==t*u*v,'both-short probability')
            a[key].append(row)
    return a,min(z),max(z)


def matched(p):
    d=prod(p)**2
    w=prod(r*(2-r) for r in p)
    single=sum(2*r*(1-r)*prod(x*x for j,x in enumerate(p) if i!=j)
               for i,r in enumerate(p))
    opt=2*d+single+F(3,4)*(w-d-single)
    target=(pair.expected(p),opt,T*(d+w),2*prod(p),T*2*prod(p))
    a,_,_=laws(p,p)
    for key,e in zip(RULES,target):
        require(all(r==a[key][0] for r in a[key]),'matched parity')
        row=a[key][0]
        require(row[1]+row[2]+2*row[3]==e,'matched expected shorts')
    return [10-9*x/2 for x in target]


def report(p,q):
    require(len(p)==len(q)==10,'ten groups')
    costs=matched(p)
    matched(q)
    a,m,M=laws(p,q)
    delta=max(abs(i-j) for i,j in zip(p,q))
    upper=1-(1-delta)**4
    d=diameter(a['product'])
    require(d==(M-m)*max(M+m,2-M-m) and d<=upper,'product diameter')
    require(diameter(a['mixed_product_8_9'])==T*d,'common gate')
    out={}
    def f(v):return round(float(v),12)
    for key,t,cost in zip(RULES,(1,1,T,1,T),costs):
        dist=diameter(a[key])
        lower=t*(M*M-m*m)
        require(dist>=lower,'event lower bound')
        out[key]=dict(test_heads_per_request=f(cost),shifted_diameter=f(dist),
                      forced_lower_bound=f(lower),attains_lower=(dist==lower),matched_diameter=0)
    return dict(max_shift=f(delta),min_z=f(m),max_z=f(M),
                worst_case_product=f(upper),rules=out)


def rates(tab):
    return [F(row[0],sum(row)) for row in tab]


def main():
    global pair,balanced
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--controllers',type=Path,default=HERE.parent/'multigroup-routing')
    parser.add_argument('--source',type=Path,default=HERE.parent/'count-privacy'/'frequencies.json')
    args=parser.parse_args()
    sys.path.insert(0,str(args.controllers.resolve()))
    import pair,balanced
    require(pair.MASKS==MASKS,'mask order')
    data=json.loads(args.source.read_text())['by_seed_and_temperature']
    results={}
    for temp in ('1','2'):
        for seed in ('17','41','79'):
            s=data[seed][temp]
            results[temp+'-'+seed]=report(rates(s['test']),rates(s['validation']))
    return dict(scope='Two positions, ten predicted groups. Six fitted examples based on the same CLINC150 splits. Live probabilities from test, reference probabilities from validation. The matched costs instead use test rates for both.',
                metric='Mean conditional evaluations per request for one or ten evaluations. TV diameter across 100 ordered label vectors on four ordered output masks. Exact rational arithmetic before rounding. Matched parity checked for both splits.',
                rules='Full uses the recurrence. Balanced uses the two-slot conditional optimum. Full 8/9 uses the constant profile. Mixed product draws one gate for the whole pair, using product with probability 8/9 and all-long otherwise.',
                results=results)


if __name__=='__main__':print(json.dumps(main(),indent=2))
