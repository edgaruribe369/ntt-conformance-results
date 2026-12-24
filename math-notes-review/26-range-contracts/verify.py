"""Exhaustive checks for the uniform thresholds, path algorithm and saved traces."""
import itertools
from fractions import Fraction
import sys
import subprocess
from planner import (frontier, Model, thresholds, regret, peak, choose, envelope, costs)
from oracle import oracle
from study import ROOT, TRAIN, MODEL, design_table, joined, paths


def partitions(n,k,m):
    if k==1:
        if 1<=n<=m:
            yield (n,)
        return
    for s in range(max(1,n-(k-1)*m),min(n-k+1,m)+1):
        for tail in partitions(n-s,k-1,m):
            yield (s,)+tail


def direct(model,l):
    n,k,m,p,h=model
    owner=[i for i,w in enumerate(l) for _ in range(w)]
    cuts=list(itertools.accumulate(l,initial=0))
    return {(a,b):p*(cuts[owner[b-1]+1]-cuts[owner[a]]-b+a)+h*(owner[b-1]-owner[a]+1)
            for a,b in itertools.combinations(range(n+1),2)}


def universal():
    layouts=cases=0
    for k,q,m in [(4,4,13),(5,4,7),(5,5,7),(6,4,6),(6,5,6),(6,6,7),(7,4,5)]:
        for p,h in [(k,1),(4096,16)]:
            model=Model(k*q,k,m,p,h)
            eq=(q,)*k
            z=direct(model,eq)
            base=max(z.values())
            limits={base:[0,0,0]}
            for l in partitions(k*q,k,m):
                if l==eq:
                    continue
                d=direct(model,l)
                layouts+=1
                bound=max(d.values())
                assert bound==peak(model,l)>base
                diff=bound-base
                pages=max(d[i,i+1] for i in range(k*q))-z[0,1]
                a=max(z[x]-v for x,v in d.items())
                b=max(z[i,i+1]-d[i,i+1] for i in range(k*q))
                rows=limits.setdefault(bound,[0,0,0])
                for i,(g,w) in enumerate(((a,diff),(b,diff),(b,pages))):
                    rows[i]=max(rows[i],Fraction(g,g+w))
            best=[0,0,0]
            for bound,values in sorted(limits.items()):
                if bound>base:
                    assert list(thresholds(model,bound-1).values())==best
                    cases+=1
                best=list(map(max,best,values))
                assert list(thresholds(model,bound).values())==best
                cases+=1
            assert list(thresholds(model).values())==best
    print('nonuniform layout cases',layouts,'cap tests',cases)


def tiny():
    tests=caps=0
    for n in range(1,10):
        q=list(itertools.combinations(range(n+1),2))[::3]+[(0,1)]*2
        for k in range(1,n+1):
            for p,h in ((1,3),(4,1),(1,1)):
                model=Model(n,k,n,p,h)
                values=[]
                for l in partitions(n,k,n):
                    d=direct(model,l)
                    values.append((max(d.values()),sum(d[r] for r in q),l))
                points=frontier(model,q)
                wanted=[]
                for b,v,l in sorted(values):
                    if not wanted or v<wanted[-1][1]:
                        wanted.append((b,v,l))
                assert points==wanted
                assert oracle(model,q)==[(b,v) for b,v,_ in wanted]
                tests+=1
                for b in {w-j for w,_,_ in wanted for j in (0,1)}:
                    assert frontier(model,q,b)==[e for e in wanted if e[0]<=b]
                    caps+=1
                hull=envelope(points,len(q))
                for r in {a for a,_ in hull}|{Fraction(c,8) for c in range(9)}:
                    assert choose(hull,r)==min(values,key=lambda e:(
                        r*e[0]+(1-r)*e[1]/len(q),e[0],e[1],e[2]))
    print('small frontier instances',tests,'hard caps',caps)


def records():
    observed=paths()
    assert joined(observed)==(ROOT/'frontiers.csv').read_text()
    assert design_table(observed)==(ROOT/'layouts.csv').read_text()
    for s,pts in observed.items():
        n=len(TRAIN[s])
        assert oracle(MODEL,TRAIN[s])==[(w,d) for w,d,_ in pts]
        for w,d,l in pts:
            assert w==max(direct(MODEL,l).values())
            assert d==costs(MODEL,TRAIN[s],l)-n*4096
        hull=envelope(pts,n)
        def score(x,t):
            return t*x[0]+(1-t)*Fraction(x[1],n)
        radii=[t for t,x in hull]+[Fraction(1)]
        for t in radii:
            assert score(choose(hull,t),t)==min(score(x,t) for x in pts)
        supported=[x for x in pts if any(score(x,t)==score(choose(hull,t),t) for t in radii)]
        print(s,'nondominated',len(pts),'intervals',len(hull),'incl ties',len(supported))
        full=regret(pts,n)[0]
        restricted=regret(supported,n)[0]
        print('regret, all and supported',full,restricted)
        if s=='fit':
            assert (full,restricted)==(8000,8160)
            assert choose(hull,Fraction(1,10))[2]==(1,1)+(9,)*14
        if s=='pooled':
            assert (full,restricted)==(8016,8112)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    tiny()
    universal()
    records()
    subprocess.run([sys.executable,'-B','verify.py'],cwd=ROOT/'trace',check=True)
    print('Paper 26 checks passed')
