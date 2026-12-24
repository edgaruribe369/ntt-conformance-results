"""Partition 28 counters into seven equally sized batches for one-batch loss."""
from itertools import combinations
from functools import lru_cache
from pathlib import Path
from math import comb
import sys
import csv
from io import StringIO
from reports import primitive, increments


def costs(u):
    return max(map(abs,u)),max(sum(max(z,0) for z in row) for row in increments(u,0))


@lru_cache(None)
def table():
    return {idx:costs(primitive(idx)) for idx in combinations(range(28),4)}


def bitmap(g):
    return sum(1<<i for i in g)


def partition(weights,threshold):
    # Partition the remaining set. Branch first on a least flexible counter.
    by=[[] for _ in range(28)]
    selected=sorted((v,g) for g,v in weights.items() if v>=threshold)
    rev={}
    for _,g in reversed(selected):
        bits=bitmap(g)
        rev[bits]=g
        for t in g:
            by[t].append(bits)
    allbits=(1<<28)-1
    @lru_cache(None)
    def solve(unused):
        if not unused:
            return ()
        best=None
        for i,options in enumerate(by):
            if unused>>i&1:
                eligible=[v for v in options if v&unused==v]
                if not eligible:
                    return None
                if best is None or len(eligible)<len(best):
                    best=eligible
                    if len(best)==1:
                        break
        for v in best:
            tail=solve(unused^v)
            if tail is not None:
                return (rev[v],)+tail
        return None
    answer=solve(allbits)
    return answer,solve.cache_info().currsize,len(selected)


def optimize(j):
    weights={g:p[j] for g,p in table().items()}
    # Per-counter best group gives a quick upper bound.
    hi=min(max(v for g,v in weights.items() if i in g) for i in range(28))+1
    lo=1
    print('model',j,'initial upper bound',hi-1)
    while lo+1<hi:
        m=(lo+hi)//2
        result,size,n=partition(weights,m)
        print('threshold',m,'exists',bool(result),'states',size,'groups',n,flush=True)
        if result is None:
            hi=m
        else:
            lo=m
    winner=partition(weights,lo)[0]
    assert sorted(t for g in winner for t in g)==list(range(28))
    assert min(weights[g] for g in winner)==lo
    no,size,n=partition(weights,lo+1)
    assert no is None
    print('first infeasible',lo+1,'states',size,'groups',n)
    print('last supported cell cap',lo-1,'batches',[(g,table()[g]) for g in winner])
    return winner,lo


def evidence():
    buf=StringIO()
    wr=csv.writer(buf,lineterminator='\n')
    wr.writerow(['loss0','loss1','loss2','loss3','box_collision_at','ordered_collision_at'])
    for g,c in table().items():
        wr.writerow([*g,*c])
    return buf.getvalue()


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    assert len(table())==comb(28,4)
    path=Path(__file__).with_name('losses.csv')
    if sys.argv[1:]==['--build']:
        path.write_text(evidence())
    else:
        assert path.read_text()==evidence()
    for B in (1,4,16,32,64,128,256,512,1024):
        print('bound',B,'guaranteed',*[sum(c[j]>B for c in table().values()) for j in range(2)])
    for k in (0,1):
        optimize(k)
