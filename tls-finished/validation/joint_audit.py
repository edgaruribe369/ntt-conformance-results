"""Finite comparison of joint reservation optimizer to raw FIFO replays."""
# SPDX-License-Identifier: MIT
import sys
from math import lcm
from pathlib import Path
from random import Random
from itertools import accumulate, combinations

sys.path.insert(0,str(Path(sys.argv[1]).resolve()))
from reserved import Pipeline
from joint import candidate, minimum_total

def clients(p,k):
    eligible=[x for x,flag in enumerate(p.offers) if flag]
    for count in range(min(k,len(eligible))+1):
        for declines in combinations(eligible,count):
            yield [s+p.extra*(i in declines) for i,s in enumerate(p.server)]

def delay(p,rates,outcomes):
    """Replay each outcome first-hand in a common clock."""
    scale=lcm(*rates)
    a,b,c=[(scale//r)*8000 for r in rates]
    worst=0
    for sizes in outcomes:
        t1=t2=t3=scale*p.release[0]
        for r,h,s,f in zip(p.release,p.hello,sizes,p.finished):
            start=r*scale
            t1=max(t1,start)+a*h
            t2=max(t2,t1)+b*s
            t3=max(t3,t2)+c*f
            worst=max(worst,t3-start)
    return (worst+scale-1)//scale + p.transit

def triples(t):
    for u in range(1,t-1):
        for d in range(1,t-u): yield (u,d,t-u-d)

def cut_check(p,k,D,cuts):
    coeffs=[]
    for i,a,b,j in cuts:
        assert 0<=i<=a<=b<=j<len(p.release)
        A=8000*sum(p.hello[i:a+1])
        B=8000*(sum(p.server[a:b+1])+p.extra*min(k,sum(p.offers[a:b+1])))
        C=8000*sum(p.finished[b:j+1])
        S=D-p.transit+p.release[j]-p.release[i]
        coeffs.append((A,B,C,S))
    return lambda u,d,f: all(A*d*f+B*u*f+C*u*d<=S*u*d*f for A,B,C,S in coeffs)

def audit(p,k,limit,exact):
    rates=tuple(triples(limit))
    outcomes=tuple(clients(p,k))
    deadline=min(delay(p,r,outcomes) for r in rates)
    if not exact: deadline+=deadline//4
    answer=minimum_total(p,k,deadline)
    best=answer["total"]
    chosen=tuple(answer["rates"])
    assert best==sum(chosen) and all(type(r)==int and r>=1 for r in chosen)
    assert delay(p,chosen,outcomes)<=deadline
    cut_feasible=cut_check(p,k,deadline,answer['cuts'])
    assert cut_feasible(*chosen)
    residual=[r for r in triples(best-1) if cut_feasible(*r)]
    assert not residual
    assert len(answer["short"])<=4
    small=cut_check(p,k,deadline,answer["short"])
    assert not any(small(*r) for r in triples(best-1))
    count=0
    for total in range(3,limit+1):
        possible=False
        for triple in triples(total):
            possible|=delay(p,triple,outcomes)<=deadline
            count+=1
        assert possible==(total>=best),(p.__dict__,k,deadline,total,answer)
    return count,len(outcomes),len(residual),len(answer['cuts'])

def check_intervals():
    rng=Random(988717)
    found=0
    for i in range(6000):
        t=rng.randint(3,21)
        rows=[]
        for _ in range(rng.randint(1,5)):
            u=rng.randint(1,t-2)
            d=rng.randint(1,t-u-1)
            f=t-u-d
            magnitude=10**(60 if i%11==0 else 1)
            a,b,c=[rng.randint(1,55)*magnitude for _ in range(3)]
            # Place one known point at or just off the boundary.
            s=a+b+c+rng.choice([-1,0,1])
            rows.append((a*u,b*d,c*f,s))
        def feasible(u,d,f):
            return all(a*d*f+b*u*f+c*u*d<=s*u*d*f for a,b,c,s in rows)
        oracle=any(feasible(*r) for r in triples(t))
        got=candidate(t,rows)
        assert (got is not None)==oracle
        if got is not None:
            assert min(got)>=1 and sum(got)==t and feasible(*got)
            found+=1
    print('6000 integer cut intersection checks passed, feasible',found)

def run():
    rng=Random(201661)
    index=rng.randint
    rows=[]
    for cycle in range(1000):
        n=index(1,6)
        r=tuple(accumulate(rng.choices((0,0,11,3500,25000,10**14),k=n)))
        sizes=lambda:[index(1,6) for _ in range(n)]
        h,s,f=sizes(),sizes(),sizes()
        k=index(0,n+2)
        flags=rng.choices((True,False),k=n)
        extra=index(0,11)
        transit=index(0,675)
        if cycle%25==0:
            h=s=f=[1]*n
            extra=0
            r=(0,)*n
        if cycle%21==0:
            h=[v*10**21 for v in h]
            s=[v*10**21 for v in s]
            f=[v*10**21 for v in f]
            extra*=10**21
        p=Pipeline(r,h,s,f,flags,extra,transit)
        row=audit(p,k,index(3,16),cycle%3)
        rows.append(row)
    print('workloads',len(rows),'triples replayed',sum(x[0] for x in rows),
          'outcome replays',sum(x[0]*x[1] for x in rows),
          'max cuts',max(x[3] for x in rows),
          'certificates without a residual triple',sum(x[2]==0 for x in rows))
    check_intervals()
    for sizes,deadline,opt in [((1,1,1),18000,5), ((1,10000,1),20000000,7)]:
        h,s,f=sizes
        p=Pipeline([0],[h],[s],[f],[False],0)
        assert minimum_total(p,0,deadline)["total"]==opt

if __name__=='__main__': run()
