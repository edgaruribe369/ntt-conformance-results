"""Finite timing profiles, exact completion and rounding amplification, Python 3.11+.
All arithmetic on counter values is integral or rational. No timing law is fitted.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product, combinations
from pathlib import Path
from math import prod, comb
import io
import csv
import argparse

HERE = Path(__file__).resolve().parent


def gate_mu(size, gate):
    """Top multilinear coefficient from a Boolean truth table on labeled masks."""
    return sum((-1)**(size-x.bit_count()) * int(gate(x)) for x in range(1<<size))


def rank(rows):
    """Binary row rank of integer bit masks by elimination."""
    pivots={}
    for x in rows:
        if x<0:
            raise ValueError("nonnegative masks required")
        while x:
            bit=x.bit_length()
            if bit not in pivots:
                pivots[bit]=x
                break
            x ^= pivots[bit]
    return len(pivots)


def spans(rows, k):
    return lambda mask: rank(x for i,x in enumerate(rows) if mask>>i&1)==k


def quota(k):
    return lambda mask: mask.bit_count()>=k


def completion(x,gate):
    """Time of first accepted prefix, supporting ties."""
    if gate(0):
        raise ValueError('empty set must be insufficient')
    for t in sorted(set(x)):
        mask=sum(1<<i for i,v in enumerate(x) if v<=t)
        if gate(mask):
            return t
    raise ValueError('full set must suffice')


def duration(x,policy):
    return sum(completion([x[i] for i in group],gate) for group,gate in policy)


def shape(maxima,policy):
    if sorted(i for g,_ in policy for i in g)!=list(range(len(maxima))):
        raise ValueError("expected a partition")
    if any(type(n)!=int or n<1 for n in maxima):
        raise ValueError("positive bin ceilings required")
    M=sum(min(maxima[i] for i in g) for g,_ in policy)
    mu=prod(gate_mu(len(group),gate) for group,gate in policy)
    return M,len(policy),mu


def margins(data,d):
    """One aligned (d-1)-coordinate histogram per omitted variable."""
    hist=[Counter() for _ in range(d)]
    for x,weight in data.items():
        for i in range(d):
            hist[i][x[:i]+x[i+1:]]+=weight
    return hist


def representative(hist):
    """Anchored inclusion-exclusion on proper margins, allowing signed mass."""
    d=len(hist)
    ans=Counter()
    for bits in range(1,(1<<d)):
        anchor=(bits & -bits).bit_length()-1
        sign=(-1)**(bits.bit_count()+1)
        for row,weight in hist[anchor].items():
            x=row[:anchor]+(0,)+row[anchor:]
            ans[tuple(0 if bits>>i&1 else v for i,v in enumerate(x))]+=sign*weight
    if margins(ans,d)!=hist:
        raise ValueError('inconsistent input margins')
    return ans


def cdf(data,policy,N):
    hist=[0]*N
    for x,p in data.items():
        s=duration(x,policy)
        if s<N:
            hist[s]+=p
    for i in range(1,N):
        hist[i]+=hist[i-1]
    return hist


def lagrange(missing,j,x):
    return prod(Q(x-v,j-v) for v in missing if j!=v)


def complete(values,M,b):
    """Recover a CDF residual from exact readings at M-b+1 distinct deadlines."""
    missing=tuple(i for i in range(M) if i not in values)
    if len(missing)!=b-1 or any(t not in range(M) for t in values):
        raise ValueError('expected exactly M-b+1 readings within the active range')
    out=[values.get(i,0) for i in range(M)]
    for j in missing:
        out[j]=-sum(lagrange(missing,j,t)*v for t,v in values.items())
    return out


def reconstruct(maxima,hist,reference,measured,policy):
    """Inputs may be probabilities or counts with the same mass convention."""
    if sorted(tuple(sorted(g)) for g,_ in policy)!=sorted(tuple(sorted(g)) for g,_ in reference):
        raise ValueError("reference partition differs")
    M,b,mu=shape(maxima,reference)
    if not mu:
        raise ValueError('zero reference coefficient')
    N=sum(maxima)
    base=representative(hist)
    cref=cdf(base,reference,N)
    res=complete({t:Q(v-cref[t],mu) for t,v in measured.items()},M,b)
    factor=shape(maxima,policy)[2]
    out=cdf(base,policy,N)
    for t,z in enumerate(res):
        out[t]+=z*factor
    return out


@lru_cache(None)
def design(M,b):
    """Exhaustive exact minimax rounding design for modest grids."""
    if not 1<=b<=M:
        raise ValueError('invalid profile')
    def score(missing):
        return max([Q(1)]+[Q(sum(abs(prod(x-k for k in missing if k!=j)) for x in range(M)),
                      abs(prod(j-k for k in missing if k!=j)))-1 for j in missing])
    allscores=[(score(c),c) for c in combinations(range(M),b-1)]
    value,choice=min(allscores)
    return value,choice,sum(s==value for s,_ in allscores),max(s for s,_ in allscores)


def csv_text(rows):
    f=io.StringIO()
    csv.writer(f,lineterminator='\n').writerows(rows)
    return f.getvalue()


def case_study():
    with (HERE/'observations.csv').open() as f:
        records=[r for r in csv.DictReader(f) if int(r['pass'])>=4]
    sample=Counter(tuple(int(r[k+'_ns'])//25000 for k in ('lookup','unwrap','read','open'))
                   for r in records)
    n=tuple(map(max,zip(*sample)))
    d=len(n)
    serial=[((i,),quota(1)) for i in range(d)]
    N=sum(n)
    M,b,mu=shape(n,serial)
    val,miss,nopt,worst=design(M,b)
    A=cdf(sample,serial,N)
    hist=margins(sample,d)
    base=representative(hist)
    B=cdf(base,serial,N)
    observed={j:z for j,z in enumerate(A) if j not in miss}
    R=reconstruct(n,hist,serial,observed,serial)
    assert R==A
    assert all(sum((x-y)*j**p for j,(x,y) in enumerate(zip(A,B)))==0 for p in range(d-1))
    print('four timers',n,len(records),len(sample),[len(h) for h in hist])
    print('removed',miss,'best',val,nopt,'worst',worst)
    print('profile at omitted deadlines',[(j,A[j],B[j]) for j in miss])
    print('nonzero residuals',sum(x!=y for x,y in zip(A,B)),max(abs(x-y) for x,y in zip(A,B)))
    rows=[['bin','direct','signed_reference','counter','prediction','raw_early','raw_late']]
    for t,z in enumerate(A):
        early=sum(int(r['total_ns'])<25000*(t+1) for r in records)
        late=sum(int(r['total_ns'])<25000*(t+d) for r in records)
        assert early<=z<=late
        rows.append([t,z,B[t],observed.get(t,''),R[t],early,late])
    return csv_text(rows)


def study():
    designs=[['phases','bins','readings','omissions','best_amplification','ties','worst_amplification']]
    for b in (2,3,4,5):
        for M in [6,8,12,16,24]+([36] if b<=4 else []):
            v,x,count,worst=design(M,b)
            designs.append([b,M,M-b+1,' '.join(map(str,x)),v,count,worst])
    print('dimensions and rounding',len(designs)-1)
    return {'rounding.csv':csv_text(designs),'recovery.csv':case_study()}


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    p=argparse.ArgumentParser()
    p.add_argument('--write',action='store_true')
    args=p.parse_args()
    for filename,text in study().items():
        if args.write:
            (HERE/filename).write_bytes(text.encode())
        else:
            assert (HERE/filename).read_bytes()==text.encode(),filename


if __name__=='__main__':
    main()
