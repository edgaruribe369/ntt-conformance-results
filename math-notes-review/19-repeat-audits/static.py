"""Coordinated date profiles for a frozen inspection inventory. Python 3.11+."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement, product
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'14-restore-audits'))
from drill import game, miss, partitions, solve


def charge(t, setup):
    return t+setup*(t>0)


def pack(union, dates, setup, cap, budget):
    """Return a feasible tuple of archive rows (columns are dates), else None."""
    if dates<1 or setup<0 or cap<1 or budget<0 or any(u<0 for u in union):
        raise ValueError("Invalid packing problem")
    need=[0]*(len(union)+1)
    for i in reversed(range(len(union))):
        u=union[i]
        need[i]=need[i+1]+u+setup*((u+cap-1)//cap)
    choices={u:sorted((p for p in product(range(min(cap,u)+1),repeat=dates)
                       if sum(p)==u),key=lambda p:(sum(a>0 for a in p),max(p)))
             for u in set(union)}

    @lru_cache(None)
    def visit(i,room):
        if i==len(union):
            return ()
        if need[i]>sum(room):
            return None
        for row in choices[union[i]]:
            if any(room[j-1]==room[j] and row[j-1]<row[j] for j in range(1,dates)):
                continue
            left=tuple(a-charge(t,setup) for a,t in zip(room,row))
            if min(left)<0:
                continue
            order=sorted(range(dates),key=lambda j:-left[j])
            tail=visit(i+1,tuple(left[j] for j in order))
            if tail is not None:
                inv=[order.index(j) for j in range(dates)]
                return (row,)+tuple(tuple(v[k] for k in inv) for v in tail)
        return None
    plan=visit(0,(budget,)*dates)
    if plan is not None:
        assert tuple(map(sum,plan))==tuple(union)
        assert all(sum(charge(t,setup) for t in day)<=budget for day in zip(*plan))
        assert all(0<=t<=cap for row in plan for t in row)
    return plan


def frontier(m,n,dates,setup,cap,budget):
    """Keep one packing per coordinatewise maximal reachable sorted union."""
    if min(m,n,dates,cap)<1 or min(setup,budget)<0:
        raise ValueError("Invalid design")
    ans={}
    possible=combinations_with_replacement(range(min(n,dates*cap),-1,-1),m)
    for u in sorted(possible,key=sum,reverse=True):
        if sum(u)+setup*sum((a+cap-1)//cap for a in u)>dates*budget:
            continue
        if any(all(i>=j for i,j in zip(p,u)) for p in ans):
            continue
        matrix=pack(u,dates,setup,cap,budget)
        if matrix is not None:
            ans[u]=matrix
    return ans


def optimize(n,plans,k):
    """Solve and verify every primal and dual inequality in exact arithmetic."""
    m=len(next(iter(plans)))
    patterns=tuple(partitions(k,m,n))
    unions=tuple(plans)
    M=[[miss(n,u,b) for b in patterns] for u in unions]
    value,pr,du=game(M)
    assert max(sum(w*M[i][j] for i,w in pr.items()) for j in range(len(patterns)))==value
    assert min(sum(w*M[i][j] for j,w in du.items()) for i in range(len(unions)))==value
    assert sum(pr.values())==sum(du.values())==1 and min((*pr.values(),*du.values()))>=0
    fixed=min((max(row),u) for row,u in zip(M,unions))
    return value,{unions[i]:w for i,w in pr.items()},{patterns[j]:w for j,w in du.items()},fixed


def draw(plans,weights,rng,n=8):
    """Exact rational mixing. Return a tuple of dates, containing archive index tuples."""
    from math import lcm
    assert sum(weights.values())==1 and min(weights.values())>=0
    den=lcm(*(w.denominator for w in weights.values()))
    z=rng.randrange(den)
    for u,w in weights.items():
        z-=int(w*den)
        if z<0:
            break
    rows=list(plans[u])
    rng.shuffle(rows)
    days=[[] for _ in rows[0]]
    for row in rows:
        objects=list(range(n))
        rng.shuffle(objects)
        head=0
        for day,t in zip(days,row):
            day.append(tuple(sorted(objects[head:head+t])))
            head+=t
        assert head<=len(objects)
    return tuple(tuple(day) for day in days)


def check_small():
    """Independent tiny enumeration includes schedules revisiting previous slots."""
    from itertools import combinations
    count=schedules=patterns=0
    for m,n,dates,setup,cap,budget,k in (
            (2,2,2,1,1,3,1),(3,2,2,1,2,4,2),(2,3,3,1,2,4,2),
            (2,3,2,0,2,2,3),(3,2,2,1,1,4,2)):
        day=[]
        names=list(range(m*n))
        for h in range(m*n+1):
            for slots in combinations(names,h):
                row=tuple(sum(i//n==a for i in slots) for a in range(m))
                if max(row)<=cap and h+setup*sum(x>0 for x in row)<=budget:
                    day.append(frozenset(slots))
        by_union={}
        for plan in product(day,repeat=dates):
            union=frozenset().union(*plan)
            row=tuple(sorted((sum(i//n==a for i in union) for a in range(m)),reverse=True))
            by_union.setdefault(row,set()).add(union)
            schedules+=1
        maximal={u for u in by_union if not any(u!=v and all(x<=y for x,y in zip(u,v))
                                                 for v in by_union)}
        got=frontier(m,n,dates,setup,cap,budget)
        assert set(got)==maximal
        for bad in combinations(names,k):
            pattern=tuple(sum(i//n==a for i in bad) for a in range(m))
            for row,unions in by_union.items():
                expected=Q(sum(s.isdisjoint(bad) for s in unions),len(unions))
                assert expected==miss(n,row,pattern)
                patterns+=1
        count+=1
    print('Tiny inventories, labeled schedules, union/failure checks',count,schedules,patterns)


def thresholds():
    """Minimum daily budget forcing detection of five fixed faults after q omissions."""
    for dates in (2,3):
        results=[]
        for q in range(5):
            distinct=76+q
            openings=10+(distinct-50+2)//3
            days=(distinct+3*openings+dates-1)//dates
            assert dates*(days-1)<min(distinct+3*openings,156+q)
            matrix=pack((8,)*9+(distinct-72,),dates,3,5,days)
            assert matrix is not None
            results.append(days)
        assert results==([67,67,69,70,70] if dates==2 else [45,45,46,47,47])
        print('Minimum budgets, dates',dates,'q=0..4',results)


def paper():
    from random import Random
    plans=frontier(10,8,2,3,5,65)
    assert len(plans)==16 and max(map(sum,plans))==74
    v,p,q,fixed=optimize(8,plans,5)
    assert v==Q(1,315368) and fixed[0]==Q(1,215040)
    assert solve(10,8,3,5,65,5)[0]==Q(108951,2319508)
    assert sum(p.values())==sum(q.values())==1
    def holes(u):
        return tuple(8-i for i in reversed(u) if i<8)
    def compact(u):
        return tuple(i for i in u if i)
    assert {holes(u):w*118263 for u,w in p.items()}=={
        (3,1,1,1,1):80640,(3,3):8820,(2,2,2,2,2):10968,(2,)+(1,)*8:7320,
        (6,1):35,(2,2,2,1,1,1,1):10480}
    assert {compact(u):w*118263 for u,w in q.items()}=={
        (5,):35,(3,1,1):75840,(3,2):8820,(2,2,1):3360,
        (1,1,1,1,1):12288,(2,1,1,1):17920}
    print('Static joint value',v,'best fixed profile',fixed[0])
    for u,w in p.items():
        print('holes',holes(u),'weight',w,'schedule',plans[u])
    for b,w in q.items():
        print('failures',compact(b),'dual weight',w)
    rng=Random(1431)
    for _ in range(1000):
        t1,t2=draw(plans,p,rng)
        assert all(set(a).isdisjoint(b) for a,b in zip(t1,t2))
        assert all(sum(charge(len(a),3) for a in t)<=65 for t in (t1,t2))
        assert tuple(sorted((len(a)+len(b) for a,b in zip(t1,t2)),reverse=True)) in p
    for dates,budgets in ((2,range(63,68)),(3,range(43,46))):
        for b in budgets:
            catalog=frontier(10,8,dates,3,5,b)
            risk=optimize(8,catalog,5)[0]
            print('dates, tokens/date, maximal profiles, max distinct, risk',
                  dates,b,len(catalog),max(map(sum,catalog)),risk)
    assert pack((2,1),2,1,1,3) is None
    print('Checks passed.')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    check_small()
    thresholds()
    paper()
