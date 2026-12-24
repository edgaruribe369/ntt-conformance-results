"""Exact planner for aligned, nonempty range reads. Python 3.11+."""
from collections import Counter
from itertools import accumulate
from typing import NamedTuple
import argparse
import json


class Model(NamedTuple):
    cells: int
    chunks: int
    max_cells: int
    cell_bytes: int
    extra: int

    def validate(self):
        if not all(type(v) is int and v>0 for v in self):
            raise ValueError("model fields must be positive integers")
        if not self.chunks<=self.cells<=self.chunks*self.max_cells:
            raise ValueError("impossible chunk count or length cap")


def limit(lengths,p,h):
    """Exact largest overhead, computed in one pass."""
    best=0
    left=None
    for j,x in enumerate(lengths):
        a=(x-1)*p
        best=max(best,a+h)
        if left is not None:
            best=max(best,a+h+j*h+left)
        left=max(left,a-j*h) if left is not None else a-j*h
    return best


def profiles(model,budget):
    """Produce coordinate caps covering every feasible layout.

    Double the center coordinate so that all endpoint tests are integral.
    For an oversize coordinate we return a box, allowing it to shrink.
    """
    model.validate()
    n,k,m,p,h=model
    if budget is None:
        return [(m,)*k]
    if type(budget) is not int or budget<0:
        raise ValueError("budget must be a nonnegative integer")
    e=budget-h
    if e<(k-1)*h:
        return []
    out=set()
    def add(caps):
        if min(caps)>=1 and sum(caps)>=n:
            assert limit(caps,p,h)<=budget
            out.add(caps)
    for i in range(k):
        for x in range(min((e//p)+1,m)):
            a=x*p
            if 2*a<=e:
                z=2*i*h-e+2*a
                add(tuple(min(m,1+(e-abs(z-2*j*h))//(2*p))
                          for j in range(k)))
            else:
                add(tuple(x+1 if i==j else min(m,1+(e-a-h*abs(i-j))//p)
                          for j in range(k)))
    return sorted(out)


def capacity(k,e):
    """Uncapped maximum length for p=h, E=e in tag units, k>=2."""
    if k<2 or e<k-1:
        raise ValueError("require k>=2 and e>=k-1")
    return k+(k*e)//2-(k*k)//4


def minimax(model):
    """Sharp aligned-range minimum when one cell outweighs all tag variation."""
    model.validate()
    n,k,m,p,h=model
    if k==1:
        return (n-1)*p+h
    if p<=(k-1)*h:
        raise ValueError("require cell_bytes > (chunks-1) * extra")
    q,r=divmod(n,k)
    d=k-1 if r==0 else (k//2 if r==1 else r-1)
    return (2*q-2+min(2,r))*p+(1+d)*h


def costs(model,requests):
    n,k,m,p,h=model
    start=Counter()
    end=Counter()
    for a,b in requests:
        if type(a) is not int or type(b) is not int or not 0<=a<b<=n:
            raise ValueError("require 0 <= start < end <= cells")
        start[a]+=1
        end[b]+=1
    f=list(accumulate((start[t] for t in range(n)),initial=0))
    g=list(accumulate(end[t] for t in range(n+1)))
    return {(x,y):(p*(y-x)+h)*(f[y]-g[x]) for x in range(n)
            for y in range(x+1,min(n,x+m)+1)}


def plan(model,requests,budget=None):
    """Minimize total charge. Resolve equal costs by lexicographic lengths."""
    boxes=profiles(model,budget)
    if not boxes:
        return None
    cost=costs(model,requests)
    n,k,*_=model
    winner=None
    for caps in boxes:
        layer={0:(0,())}
        tail=sum(caps)
        for j,cap in enumerate(caps):
            tail-=cap
            nxt={}
            for x,(value,path) in layer.items():
                for y in range(max(x+1,n-tail),min(n-k+j+1,x+cap)+1):
                    candidate=(value+cost[x,y],path+(y-x,))
                    if y not in nxt or candidate<nxt[y]:
                        nxt[y]=candidate
            layer=nxt
        if winner is None or layer[n]<winner:
            winner=layer[n]
    return winner


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',help='JSON model, requests and optional budget')
    args=parser.parse_args()
    with open(args.input) as f:
        data=json.load(f)
    m=Model(**data['model'])
    solution=plan(m,data['requests'],data.get('budget'))
    if solution is None:
        print(json.dumps({"status":"infeasible"}))
        raise SystemExit(2)
    value,lengths=solution
    print(json.dumps({"status":"optimal","cost":value,"lengths":lengths,
                      "worst":limit(lengths,m.cell_bytes,m.extra)}))


if __name__=='__main__':
    main()

