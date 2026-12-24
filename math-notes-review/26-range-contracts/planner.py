"""Exact minimum worst mean under arbitrary-request contamination (Paper 26)."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import accumulate
from typing import NamedTuple
import json


class Model(NamedTuple):
    cells: int
    chunks: int
    max_cells: int
    cell_bytes: int
    extra: int

    def validate(self):
        n,k,m,p,h=self
        if not all(type(v) is int and v>0 for v in self) or not k<=n<=m*k:
            raise ValueError('invalid model')


def peak(model,widths):
    n,k,m,p,h=model
    costs=[(s-1)*p for s in widths]
    return h+max(v+w+(j-i)*h if i!=j else v
                 for i,v in enumerate(costs) for j,w in enumerate(costs) if j>=i)


def thresholds(model,budget=None):
    """Universal radii for equal widths under three support assumptions."""
    model.validate()
    n,k,m,p,h=model
    q=n//k
    if not (n==k*q and 4<=q<=k and m>q and p>(k-1)*h):
        raise ValueError('need n=k*q, 4<=q<=k, M>q and p>(k-1)*h')
    delta=p-(k//2)*h
    equal=2*p*(q-1)+k*h
    if budget is not None and (type(budget) is not int or budget<equal):
        raise ValueError('invalid or infeasible cap')
    if budget is not None and budget<equal+delta:
        return dict.fromkeys(('any_any','page_any','page_page'),Fraction(0))
    s=q-1 if budget is None else min(q-1,max(1,(budget-equal-2*p)//h+k))
    r1=Fraction(p*q+h,delta)
    r2=max(Fraction(p,delta),Fraction(s*p,2*p+(s-k)*h))
    return dict(any_any=r1/(1+r1),page_any=r2/(1+r2),page_page=Fraction(s,1+s))


def candidates(model):
    n,k,m,p,h=model
    return sorted({s*p+(d+1)*h for s in range(2*m-1) for d in range(1,k)}
                  if k>1 else {(n-1)*p+h})


@lru_cache(None)
def boxes(model,bound):
    """Paper 23's cap cover. Each box is an upper bound on every width."""
    n,k,m,p,h=model
    b=bound-h
    if b<(k-1)*h:
        return ()
    pool=set()
    for i in range(k):
        for x in range(min(m,1+b//p)):
            a=p*x
            if 2*a<=b:
                c=2*i*h+2*a-b
                caps=tuple(min(m,1+(b-abs(2*j*h-c))//(2*p)) for j in range(k))
            else:
                caps=tuple(x+1 if j==i else min(m,1+(b-a-h*abs(i-j))//p) for j in range(k))
            if min(caps)>0 and sum(caps)>=n:
                pool.add(caps)
    # Remove contained boxes, preserving a deterministic order.
    out=[]
    for caps in sorted(pool,key=lambda v:(sum(v),v),reverse=True):
        if not any(all(a<=b for a,b in zip(caps,other)) for other in out):
            out.append(caps)
    return tuple(out)


def matrix(model,requests):
    n,k,m,p,h=model
    if not requests:
        raise ValueError('at least one request required')
    start,end=Counter(),Counter()
    for a,b in requests:
        if not (type(a) is int and type(b) is int and 0<=a<b<=n):
            raise ValueError('invalid request, require 0<=start<end<=cells')
        start[a]+=1
        end[b]+=1
    left=list(accumulate((start[x] for x in range(n)),initial=0))
    right=list(accumulate(end[y] for y in range(n+1)))
    return [[(p*(y-x)+h)*(left[y]-right[x]) for y in range(n+1)] for x in range(n)]


def costs(model,requests,widths):
    charge=matrix(model,requests)
    cuts=list(accumulate(widths,initial=0))
    return sum(charge[x][y] for x,y in zip(cuts,cuts[1:]))


def frontier(model,requests,budget=None):
    """Return every nondominated (worst excess, nominal excess sum, widths)."""
    model.validate()
    n,k,m,p,h=model
    if budget is not None and (type(budget) is not int or budget<0):
        raise ValueError('invalid hard cap')
    charge=matrix(model,requests)
    useful=sum(p*(b-a) for a,b in requests)

    @lru_cache(maxsize=4096)
    def best(caps):
        if not caps:
            return {0:(0,())}
        prev=best(caps[:-1])
        rem=k-len(caps)
        out={}
        for x,(v,w) in prev.items():
            for y in range(max(x+1,n-rem*m),min(n-rem,x+caps[-1])+1):
                z=v+charge[x][y]
                if y not in out or z<out[y][0] or (z==out[y][0] and w<out[y][1][:-1]):
                    out[y]=(z,w+(y-x,))
        return out

    out=[]
    for b in candidates(model)[::-1]:
        if budget is not None and b>budget:
            continue
        if out and b>=out[-1][0]:
            continue
        opts=boxes(model,b)
        if not opts:
            break
        value,widths=min(best(c)[n] for c in opts)
        if out and value-useful==out[-1][1]:
            out.pop()
        out.append((peak(model,widths),value-useful,widths))
    best.cache_clear()
    return out[::-1]


def envelope(points,count):
    """Lower envelope ordered by increasing drift. Break ties at a safer plan."""
    hull=[]
    for point in points[::-1]:
        w,d,_=point
        boundary=Fraction(0)
        while hull:
            _,(prev,loss,_)=hull[-1]
            boundary=Fraction(d-loss,d-loss+count*(prev-w))
            if boundary>hull[-1][0]:
                break
            hull.pop()
            boundary=Fraction(0)
        hull.append((boundary,point))
    return hull


def choose(hull,rho):
    if not 0<=rho<=1:
        raise ValueError('radius outside [0,1]')
    return next(point for start,point in hull[::-1] if start<=rho)


def regret(points,count,lo=Fraction(0),hi=Fraction(1)):
    """Worst loss vs. the robust planner supplied the correct contamination fraction."""
    if not 0<=lo<=hi<=1:
        raise ValueError('invalid interval')
    def ev(row,r):
        return r*row[0]+(1-r)*Fraction(row[1],count)
    extrema=[(r,min(ev(row,r) for row in points)) for r in (lo,hi)]
    return min((max(ev(row,r)-base for r,base in extrema),row) for row in points)


def main():
    if not __debug__:
        raise RuntimeError('enable assertions')
    p=ArgumentParser(description=__doc__)
    p.add_argument('input',help='JSON with model, requests, and optional budget')
    p.add_argument('--radius',default='1/10',help='fraction or decimal in [0,1]')
    a=p.parse_args()
    with open(a.input) as f:
        data=json.load(f)
    m=Model(**data['model'])
    q=data['requests']
    r=Fraction(a.radius)
    parts=frontier(m,q,data.get('budget'))
    if not parts:
        print(json.dumps({'status':'infeasible'}))
        raise SystemExit(2)
    hull=envelope(parts,len(q))
    w,d,widths=choose(hull,r)
    value=(1-r)*Fraction(d,len(q))+r*w
    delta,opt=regret(parts,len(q))
    n,k,max_len,page,tag=m
    universal=None
    if n%k==0 and 4<=n//k<=k and max_len>n//k and page>(k-1)*tag:
        universal={key:str(val) for key,val in thresholds(m,data.get('budget')).items()}
    print(json.dumps(dict(status='optimal',widths=widths,worst_excess=w,
                          universal=universal,regret=str(delta),regret_widths=opt[2],
                          nominal_excess=str(Fraction(d,len(q))),robust_excess=str(value),
                          transitions=[(str(t),x[0]) for t,x in hull]),indent=2))


if __name__=='__main__':
    main()
