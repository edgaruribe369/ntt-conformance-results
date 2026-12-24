"""Offline independent checks, using only the Python standard library."""
from collections import Counter
import csv
from itertools import accumulate,combinations
from pathlib import Path
import sys
from sensitivity import simulate
from planner import Model,capacity,limit,plan,profiles,minimax
from study import MODEL,N,K,M,P,H,BUDGETS,TRACES,table

ROOT=Path(__file__).resolve().parent


def oracle(layout,trace,p,h):
    # Label every cell separately. Avoid the two endpoint and histogram formulas.
    owner=[j for j,t in enumerate(layout) for _ in range(t)]
    sizes=[p*t+h for t in layout]
    total=returned=count=peak=0
    for a,b in trace:
        labels=set(owner[a:b])
        read=sum(sizes[i] for i in labels)
        count+=len(labels)
        total+=read
        returned+=p*(b-a)
        peak=max(peak,read-p*(b-a))
    return total,returned,count,peak


def all_reads(n):
    return list(combinations(range(n+1),2))


def compositions(n,k):
    for cuts in combinations(range(1,n),k-1):
        points=(0,*cuts,n)
        yield tuple(y-x for x,y in zip(points,points[1:]))


def tiny():
    layouts=cases=memb=0
    for n in range(1,10):
        scan=all_reads(n)
        trace=scan[::3]+[(0,1)]*3+[(0,n)]
        for k in range(1,n+1):
            for m in sorted({n,(n+k-1)//k}):
                for p,h in ((1,1),(4,1),(2,3)):
                    model=Model(n,k,m,p,h)
                    vals=[]
                    for l in compositions(n,k):
                        if max(l)>m:
                            continue
                        layouts+=1
                        peak=oracle(l,scan,p,h)[3]
                        assert peak==limit(l,p,h)
                        vals.append((peak,oracle(l,trace,p,h)[0],l))
                    assert vals
                    # Every combinatorial breakpoint, from both sides.
                    for b in {x-d for x,_,_ in vals for d in (0,1)}|{None}:
                        cases+=1
                        boxes=profiles(model,b)
                        brute=[]
                        for x,v,l in vals:
                            ok=b is None or x<=b
                            memb+=1
                            assert ok==any(all(a<=c for a,c in zip(l,row)) for row in boxes)
                            if ok:
                                brute.append((v,l))
                        assert plan(model,trace,b)==min(brute,default=None)
    print('Layout parameter cases, optimization cases, membership tests:',layouts,cases,memb)


def capacity_check():
    # Exhaustive vectors of nonnegative excesses under pairwise bounds.
    def maxima(x,k,e):
        if len(x)==k:
            return sum(x)+k
        top=min([e]+[e-v-(len(x)-j) for j,v in enumerate(x)])
        return max((maxima(x+[v],k,e) for v in range(top+1)),default=-1)
    tried=0
    for k in range(2,8):
        for e in range(k-1,13):
            assert maxima([],k,e)==capacity(k,e)
            tried+=1
    print('Direct capacity comparisons:',tried)


def minimax_check():
    count=seen=0
    for n in range(1,16):
        for k in range(1,n+1):
            cap=(n+k-1)//k
            best={}
            for l in compositions(n,k):
                seen+=1
                # Directly test all distinct endpoint pairs plus single chunks.
                v=max([16*(t-1)+1 for t in l]+[
                    16*(l[i]+l[j]-2)+j-i+1 for i,j in combinations(range(k),2)])
                for m in {cap,n}:
                    if max(l)<=m:
                        best[m]=min(best.get(m,v),v)
            for m,v in best.items():
                assert v==minimax(Model(n,k,m,16,1))
                count+=1
    print('Minimax cases and compositions:',count,seen)


def prefix(cost,budget):
    # A second DP with a prefix maximum and no interval profiles.
    states={(0,None):(0,())}
    for j in range(K):
        nxt={}
        for (x,prior),(val,path) in states.items():
            for t in range(1,min(M,N-x)+1):
                y=x+t
                if not N-(K-j-1)*M<=y<=N-(K-j-1):
                    continue
                a=P*(t-1)
                if budget is not None:
                    if a+H>budget or prior is not None and a+(j+1)*H+prior>budget:
                        continue
                    r=max(prior,a-j*H) if prior is not None else a-j*H
                else:
                    r=None
                candidate=(val+cost[x,y],path+(t,))
                if (y,r) not in nxt or candidate<nxt[y,r]:
                    nxt[y,r]=candidate
        states=nxt
    return min(states.values(),default=None)


def check(path):
    assert table()==(ROOT/'layouts.csv').read_text()
    with (ROOT/'layouts.csv').open() as f:
        layouts={r['design']:tuple(map(int,r['lengths'].split())) for r in csv.DictReader(f)}
    targets={**TRACES,'scan':all_reads(N)}
    pending={(l,t) for l in layouts for t in targets}
    totals=Counter()
    with (path/'reads.csv').open() as f:
        for row in csv.DictReader(f):
            l,t=row['design'],row['trace']
            pending.remove((l,t))
            trace=targets[t]
            assert int(row['exact'])==int(row['requests'])==len(trace)
            assert oracle(layouts[l],trace,P,H)==tuple(int(row[c]) for c in (
                'input_bytes','returned_bytes','opens','observed_max_extra'))
            for c in ('exact','opens','input_bytes','returned_bytes'):
                totals[c]+=int(row[c])
    assert not pending
    print('Complete range exercise:',totals)
    trace=TRACES['fit']
    cost={(x,y):(P*(y-x)+H)*sum(a<y and b>x for a,b in trace)
          for x in range(N) for y in range(x+1,min(x+M,N)+1)}
    assert prefix(cost,BUDGETS['tight']-1) is None
    for name,budget in BUDGETS.items():
        best=prefix(cost,budget)
        assert best==(oracle(layouts[name],trace,P,H)[0],layouts[name])
        print('Independent optimum',name,best[0],'boxes',len(profiles(MODEL,budget)))


if __name__=='__main__':
    if not __debug__ or len(sys.argv)>2:
        raise RuntimeError('run with assertions enabled and at most one evidence directory')
    tiny()
    capacity_check()
    minimax_check()
    check(Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'evidence')
    assert simulate()==(ROOT/'sensitivity.csv').read_text()
    print('Paper 23 checks passed')

