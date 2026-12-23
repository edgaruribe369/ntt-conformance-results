# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Minimize TLS application-record bytes subject to permutation invariance."""
from itertools import accumulate


def divup(x,y):
    return (x+y-1)//y

def split(size,limit):
    if size<1 or limit<1:raise ValueError('positive capacity required')
    n,r=divmod(size,limit)
    return (limit,)*n+((r,) if r else ())

def breakpoints(n):
    # ceil(n/d) = floor((n-1)/d)+1, skip each constant range.
    d=1
    while d<=n:
        v=(n-1)//d
        yield v+1
        if not v:return
        d=(n-1)//v+1

def solve(sizes,b=1,limit=16384,overhead=22,slow=False,units=None):
    """One equal weight per entry, including repeats. Multiply entries for integer weights.
    Ranking by total wire cost, then fewest records, then capacity and residue.
    """
    if not sizes or any(type(x) is not int or x<1 for x in (*sizes,b,limit,overhead)):
        raise ValueError('positive sizes, batch, limit and overhead required')
    if units is not None:trial=units
    elif slow:trial=range(1,b*max(sizes)+1)
    else:trial=sorted({s for a in set(sizes) for s in breakpoints(b*a)})
    top=None
    for s in trial:
        t=[divup(b*a,s) for a in sizes]
        rec=divup(s,limit)
        residues=range(b) if slow else sorted({u%b for u in t})
        for r in residues:
            k=tuple(u+(r-u)%b for u in t)
            key=((s+overhead*rec)*sum(k),rec*sum(k),s,r)
            if top is None or key<top[0]:top=(key,k)
    (cost,nrec,s,r),k=top
    return dict(b=b,limit=limit,overhead=overhead,unit=s,residue=r,
                exponents=k,cost_numerator=cost,records_numerator=nrec,
                denominator=b*len(sizes))

def attainable(k,b,upper):
    """All additive endpoints in units through upper, including zero.
    Each b-object flush has integer cost sum(k)/b in units.
    """
    lo=min(k)
    if not all((v-lo)%b==0 for v in k):raise ValueError('residues')
    steps={(v-lo)//b for v in k}
    extra={0}
    for _ in range(b):extra={x+d for x in extra for d in steps if x+d+lo<=upper}
    denominations=sorted(lo+x for x in extra)
    reachable=bytearray(upper+1)
    reachable[0]=1
    for d in denominations:
        for j in range(d,upper+1):
            reachable[j]|=reachable[j-d]
    return [i for i,v in enumerate(reachable) if v]

def plan(policy,order,compact=False):
    """Yield a list of per-flush words. Each integer is the content bytes in one record.
    A gap never extends past the next reachable endpoint. No future objects are needed.
    """
    b=policy['b']
    if len(order)%b:raise ValueError('whole blocks required')
    k=policy['exponents']
    s,c=policy['unit'],policy['limit']
    ends=list(accumulate(sum(k[j] for j in order[p:p+b])//b for p in range(0,len(order),b)))
    if not ends:return []
    marks=attainable(k,b,ends[-1]) if compact else range(ends[-1]+1)
    out=[]
    prev=0
    block=()
    for y in marks[1:]:
        block+=split((y-prev)*s,c)
        prev=y
        if y==ends[len(out)]:
            out.append(block)
            block=()
    if len(out)!=len(ends):raise ValueError('unreachable endpoint')
    return out
