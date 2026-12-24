# SPDX-License-Identifier: MIT
"""Independent exhaustive and seeded cross-checks of holdback and timing models."""
import random
import itertools
from planner import *
from temporal import solve

def outs(sites,f,g):
    n=len(sites); out=[]
    names=sorted(set(sites))
    # Enumerate *all* allowed outage cardinalities, not just maxima.
    for a in range(min(f,len(names))+1):
        for ds in itertools.combinations(names,a):
            live=[i for i in range(n) if sites[i] not in ds]
            for b in range(min(g,len(live))+1):
                for dead in itertools.combinations(live,b):
                    out.append(set(live)-set(dead))
    return out

def direct_ok(r,scenarios,req):
    return all(sum(r[i] for i in ids if i in surv)>=d for ids,d in req for surv in scenarios)

def comps(t,n):
    if n==1:
        yield (t,); return
    for a in range(t+1):
        for q in comps(t-a,n-1): yield (a,)+q

def flat_tests():
    num=0
    for n in range(2,5):
        for f in range(n):
            for h in range(1,4):
                for t in range(6):
                    best={}
                    for x in comps(t,n):
                        for r in itertools.product(*(range(h*a+1) for a in x)):
                            surv=sum(sorted(r)[:n-f])
                            for d in range(surv+1):
                                best[d]=min(sum(r),best.get(d,10**9))
                    for d in range(t*h+1):
                        if d not in best:
                            assert t<flat_immediate(n,f,h,d); continue
                        x,r=flat_holdback(n,f,h,d,t)
                        assert sum(r)==best[d]
                        for e in {0,h*t-best[d],h*t-best[d]+1}:
                            xx,y,rr=flat_delayed(n,f,h,e,d)
                            assert sum(y)==e and sum(sorted(rr)[:n-f])>=d
                            if h*t-best[d]>=e:
                                assert sum(xx)<=t
                            else:
                                assert sum(xx)>t
                        num+=1
    print("Exact flat holdback comparisons:",num)

def bound_tests():
    rng=random.Random(78123); checked=0
    for _ in range(400):
        n=rng.randint(3,8); sites=[rng.randrange(4) for _ in range(n)]
        f,g=rng.randrange(3),rng.randrange(3); h=rng.randint(1,8)
        cap=[h*rng.randrange(4) for _ in range(n)]
        sc=outs(sites,f,g)
        a=list(range(n//2)); b=list(range(n//2,n)); alln=list(range(n))
        da=rng.randint(0,surviving(cap,sites,a,f,g)); db=rng.randint(0,surviving(cap,sites,b,f,g))
        total=surviving(cap,sites,alln,f,g)
        if da+db>total: continue
        d=rng.randint(da+db,total); e=rng.randint(0,total-d)
        req=[(a,da),(b,db),(alln,d)]
        assert direct_ok(cap,sc,req)
        r=trim_holdback(cap,sites,req,f,g)
        assert direct_ok(r,sc,req) and sum(r)<=(f+1)*(g+1)*d
        for i,q in enumerate(r):
            if q:
                rr=r[:]; rr[i]-=1; assert not direct_ok(rr,sc,req)
        x,y,res=augment_immediate([c//h for c in cap],h,sites,req,e,f,g)
        assert direct_ok(res,sc,req) and sum(y)==e
        assert sum(x)-sum(cap)//h<=price_bound(sum(cap)//h,f,g)
        checked+=1
    print("Direct outage and price-bound random comparisons:",checked)
    count=0
    for f,g in [(0,0),(1,0),(0,1),(1,1),(2,1)]:
        for k in (1,2,4,8,16):
            family=gap_family(k,f,g,3)
            beta=(f+1)*(g+1)
            assert sum(family["delayed"])==k*beta+(k-1)*(beta-1)
            assert sum(family["delayed"])-sum(family["immediate"])<=price_bound(k*beta,f,g)
            count+=1
    print("Sharp-family cases:",count)

def assignments(c, jobs, rates, live):
    n=len(c); atoms=[]
    for eligible,a,b,d in jobs: atoms.extend([[(i,t) for i in eligible if i in live for t in range(a,b+1)] for _ in range(d)])
    for chosen in itertools.product(*atoms):
        slot={}; busy=[0]*n
        for i,t in chosen:
            busy[i]+=1; slot[i,t]=slot.get((i,t),0)+1
        if all(q<=r for q,r in zip(busy,c)) and all(v<=rates[i][t] for (i,t),v in slot.items()):
            yield [q-b for q,b in zip(c,busy)]

def brute(initial,caps,h,sites,jobs,rates,req,f,g,delayed):
    sc=outs(sites,f,g)
    for x in sorted(itertools.product(*(range(c+1) for c in caps)),key=sum):
        c=[b+h*a for b,a in zip(initial,x)]
        if delayed:
            ok=any(direct_ok(r,sc,req) for r in assignments(c,jobs,rates,set(range(len(c)))))
        else:
            ok=all(any(direct_ok(r,[s],req) for r in assignments(c,jobs,rates,s)) for s in sc)
        if ok: return sum(x)
    return None

def temporal_tests():
    rng=random.Random(554332); checked=0; feasible=0
    for case in range(50):
        n=rng.randint(2,4); h=rng.randint(1,3); initial=[rng.randrange(2) for _ in range(n)]
        caps=[rng.randint(1,2) for _ in range(n)]; sites=[rng.randrange(3) for _ in range(n)]
        rates=[[rng.randrange(3) for _ in range(2)] for _ in range(n)]
        f,g=rng.randrange(2),rng.randrange(2)
        jobs=[]
        for _ in range(rng.randint(1,2)):
            a=rng.randrange(2); b=rng.randrange(a,2)
            elig=[i for i in range(n) if rng.random()<.7]
            jobs.append((elig,a,b,rng.randint(0,2)))
        a=list(range(n//2)); b=list(range(n//2,n)); da,db=rng.randrange(2),rng.randrange(2)
        req=[(a,da),(b,db),(list(range(n)),da+db+rng.randrange(2))]
        for delay in (True,False):
            expected=brute(initial,caps,h,sites,jobs,rates,req,f,g,delay)
            got,size=solve(initial,caps,h,sites,jobs,rates,req,f,g,delay)
            assert (None if got is None else sum(got["x"]))==expected,(case,delay,expected,got)
            feasible+=got is not None; checked+=1
    print("Independent assignment and all-outage enumeration vs MILP:",checked,"(",feasible,"feasible )")

if __name__=="__main__":
    flat_tests(); bound_tests(); temporal_tests()
    x,y,r=flat_delayed(4,1,32,61,2)
    assert sum(x)==3
    print("31/32-position rounding example: provision",x,"early",y,"future",r)
    print("All checks passed.")
