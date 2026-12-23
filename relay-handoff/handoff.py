# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""All feasible duplicate-service intervals on common and exclusive resources."""
from itertools import product
from random import Random
from statistics import median
import argparse,json
from rates import DOI, observations

EMPTY=(0,0,0,0)


def leaf(x):
    y=max(0,x)
    return x,y,y,y


def join(a,b):
    za,pa,sa,ma=a
    zb,pb,sb,mb=b
    return za+zb,max(pa,za+pb),max(sb,zb+sa),max(ma,mb,sa+pb)


class Queue:
    def __init__(self):
        self.left=[]
        self.right=[]

    def aggregate(self):
        return join(self.left[-1] if self.left else EMPTY,
                    self.right[-1][1] if self.right else EMPTY)

    def put(self,x):
        self.right.append((x,join(self.right[-1][1] if self.right else EMPTY,x)))

    def pop(self):
        if not self.left:
            while self.right:
                x=self.right.pop()[0]
                self.left.append(join(x,self.left[-1] if self.left else EMPTY))
        self.left.pop()


def baseline(g):
    a=EMPTY
    for v in g:
        a=join(a,leaf(v))
    return a[-1]


def latest(g,extra,B):
    """Largest d for every c under post-slot netting. None if baseline fails."""
    n=len(g)
    if len(extra)!=n or any(type(v) is not int for v in g) or any(
            type(v) is not int or v<0 for v in [B,*extra]):
        raise ValueError("signed integer deficits, nonnegative capacity and increments")
    left=[EMPTY]
    for val in g:
        left.append(join(left[-1],leaf(val)))
    if left[-1][-1]>B:
        return None
    right=[EMPTY]*(n+1)
    for i in reversed(range(n)):
        right[i]=join(leaf(g[i]),right[i+1])
    q=Queue()
    d=0
    answer=[]
    for c in range(n+1):
        while d<n:
            x=leaf(g[d]+extra[d])
            if join(join(left[c],join(q.aggregate(),x)),right[d+1])[-1]>B:
                break
            q.put(x)
            d+=1
        answer.append(d)
        if d>c:
            q.pop()
        else:
            d+=1
    return answer


def required(g,extra,stamps,h):
    """All minimal capacities to duplicate for h seconds or to the following boundary."""
    n=len(g)
    if len(stamps)!=n+1 or len(extra)!=n or any(x>=y for x,y in zip(stamps,stamps[1:])):
        raise ValueError("length or timestamps")
    if any(type(x) is not int or x<0 for x in [*extra,h]):
        raise ValueError("negative or nonintegral increment or duration")
    suffix=[EMPTY]*(n+1)
    for i in reversed(range(n)):
        suffix[i]=join(leaf(g[i]),suffix[i+1])
    q=Queue()
    lead=EMPTY
    d=0
    result=[]
    for c in range(n+1):
        if stamps[c]+h>stamps[-1]:
            break
        while stamps[d]<stamps[c]+h:
            q.put(leaf(g[d]+extra[d]))
            d+=1
        result.append(join(join(lead,q.aggregate()),suffix[d])[-1])
        if d>c:
            q.pop()
        else:
            d+=1
        if c<n:
            lead=join(lead,leaf(g[c]))
    return result


def network(shared,old,new,n):
    """Shared rows are (base deficits, extra charges, capacity).
    Old and new rows are (supply, request volume, capacity).
    """
    if type(n) is not int or n<0:
        raise ValueError("nonnegative length")
    cut,stop=0,n
    for prior,side in ((True,old),(False,new)):
        for s,d,B in side:
            if len(s)!=n or len(d)!=n or any(type(z) is not int or z<0 for z in [*s,*d,B]):
                raise ValueError("exclusive count data")
            w=0
            if prior:
                for i in range(n):
                    w=max(0,w+d[i]-s[i])
                    if w>B:
                        stop=min(stop,i)
                        break
            else:
                for i in reversed(range(n)):
                    w=max(0,w+d[i]-s[i])
                    if w>B:
                        cut=max(cut,i+1)
                        break
    out=[stop]*(n+1)
    for g,e,B in shared:
        if len(g)!=n:
            raise ValueError("common length")
        r=latest(g,e,B)
        if r is None:
            return [None]*(n+1)
        out=list(map(min,out,r))
    return [d if d>=c>=cut else None for c,d in enumerate(out)]


def direct(shared,old,new,n):
    """All cuts, direct forward inventory simulation."""
    def okay(net,B):
        v=B
        for x in net:
            v=min(B,v-x)
            if v<0:
                return False
        return True
    ans=[]
    for c in range(n+1):
        best=None
        for d in range(c,n+1):
            tests=[okay([g[i]+e[i]*(c<=i<d) for i in range(n)],B) for g,e,B in shared]
            tests.extend(okay([a[i]*(i<d)-s[i] for i in range(n)],B) for s,a,B in old)
            tests.extend(okay([a[i]*(i>=c)-s[i] for i in range(n)],B) for s,a,B in new)
            if all(tests):
                best=d
        ans.append(best)
    return ans


def test():
    count=0
    for n in range(5):
        for g,e,B in product(product((-1,0,1),repeat=n),product(range(3),repeat=n),range(4)):
            row=([(g,e,B)],[],[],n)
            if network(*row)!=direct(*row):
                raise ArithmeticError(row)
            count+=1
    rnd=Random(146)
    for _ in range(3000):
        n=rnd.randrange(1,9)
        def draws(offset):
            return [([rnd.randrange(6)-offset for j in range(n)],
                     [rnd.randrange(4) for j in range(n)],rnd.randrange(11))
                    for _ in range(rnd.randrange(3))]
        row=(draws(4),draws(0),draws(0),n)
        if network(*row)!=direct(*row):
            raise ArithmeticError(row)
        t=[0]
        for _ in range(n):
            t.append(t[-1]+rnd.randrange(1,6))
        h=rnd.randrange(12)
        for g,e,B in row[0]:
            needs=required(g,e,t,h)
            curve=latest(g,e,B) or [None]*(n+1)
            for c,v in enumerate(needs):
                if (v<=B)!=(curve[c] is not None and t[curve[c]]>=t[c]+h):
                    raise ArithmeticError("duration control")
    return count,3000


def experiments(folder):
    rows=[]
    for name,hold in product(["COW","T12"],["earlier","later"]):
        times,dt,s=observations(folder,name,hold)
        d=[950_000_000*u for u in dt]
        g=[a-b for a,b in zip(d,s)]
        floor=baseline(g)
        n=len(dt)
        needs=required(g,d,times,600)
        for add in (0,60,300,900):
            B=floor+add*10**9
            last=latest(g,d,B)
            periods=[times[j]-times[i] for i,j in enumerate(last) if times[i]+600<=times[-1]]
            if [v<=B for v in needs]!=[w>=600 for w in periods]:
                raise ArithmeticError("inconsistent minimum capacity")
            k=max(range(len(periods)),key=periods.__getitem__)
            positions=sorted(set([k]+list(range(0,n,251))))
            for i in positions:
                j=last[i]
                def feasible(stop):
                    excess=0
                    for p in range(n):
                        excess=max(0,excess+g[p]+(d[p] if i<=p<stop else 0))
                        if excess>B:
                            return False
                    return True
                if not feasible(j) or (j<n and feasible(j+1)):
                    raise ArithmeticError("field boundary")
            rows.append(dict(trace=name,hold=hold,base_capacity=floor,extra=add,
                        minimum_ten_minute_capacity=min(needs),all_ten_minute_capacity=max(needs),
                        starts=len(periods),ten_minute_windows=sum(v>=600 for v in periods),
                        minimum_seconds=min(periods),median_seconds=median(periods),
                        maximum_seconds=max(periods),argmax_index=k,checked_starts=len(positions)))
    return rows


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder",nargs="?")
    folder=p.parse_args().folder
    report=dict(tests_exhaustive_seeded=test())
    if folder:
        report.update(source=DOI,units="base in 1e-9 normalized rate-seconds, extra in whole normalized rate-seconds",
                      demand_rate=.95,rows=experiments(folder))
    print(json.dumps(report,indent=1))
