# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact rational parametric gate planning in the single-cut regime."""
from collections import deque
from dataclasses import dataclass
from fractions import Fraction

def ancestors(parents):
    n=len(parents);D={}
    if any(any(not isinstance(j,int) or not 0<=j<n or i==j for j in p)
           for i,p in enumerate(parents)): raise ValueError("invalid prerequisite")
    while len(D)<n:
        ready=[i for i,p in enumerate(parents) if i not in D and p<=D.keys()]
        if not ready: raise ValueError("cyclic prerequisites")
        for i in ready:D[i]=frozenset({i}).union(*(D[j] for j in parents[i]))
    return tuple(D[i] for i in range(n))

def flow_extremes(N,arcs,s,t):
    """Exact integer max flow and least/greatest source-side minimum cuts."""
    cap=[{} for _ in range(N)]
    for u,v,a in arcs:
        if a<0: raise ValueError("negative capacity")
        cap[u][v]=cap[u].get(v,0)+a
        cap[v].setdefault(u,0)
    f=0
    while True:
        q=deque([s]);prev={s:-1}
        while q and t not in prev:
            u=q.popleft()
            for v,a in cap[u].items():
                if a>0 and v not in prev:prev[v]=u;q.append(v)
        if t not in prev:break
        path=[];v=t
        while v!=s:u=prev[v];path.append((u,v));v=u
        delta=min(cap[u][v] for u,v in path);f+=delta
        for u,v in path:cap[u][v]-=delta;cap[v][u]+=delta
    # least min cut = residual vertices reachable from s. Greatest =
    # complement of vertices having a positive-residual path to t.
    Q=deque([t]);reach_t={t}
    while Q:
        v=Q.popleft()
        for u in range(N):
            if u not in reach_t and cap[u].get(v,0)>0:
                reach_t.add(u);Q.append(u)
    return f,frozenset(prev),frozenset(range(N))-reach_t

@dataclass(frozen=True)
class Choice:
    gate:frozenset
    cost:int
    pending:int
    def value(self,x):return self.cost+x*self.pending

class Model:
    def __init__(self,parents,known,unknown,cost,penalty):
        self.P=tuple(frozenset(p) for p in parents);self.n=len(self.P)
        self.K=tuple(frozenset(r) for r in known);self.U=tuple(frozenset(r) for r in unknown)
        self.c=tuple(cost);self.d=tuple(penalty)
        if len(self.c)!=self.n or len(self.d)!=len(self.U) or any(not isinstance(x,int) for x in self.c+self.d):
            raise ValueError("integer price vectors must match dimensions")
        if any(d<0 for d in self.d):raise ValueError("negative row penalty")
        if any(any(not isinstance(i,int) or not 0<=i<self.n for i in F) for F in self.K+self.U):
            raise ValueError("invalid row")
        down=ancestors(self.P)
        C=frozenset()
        for F in self.K:
            if not F:raise ValueError("empty hard row: infeasible")
            C|=frozenset.intersection(*(down[f] for f in F))
        if any(not C&F for F in self.K):raise ValueError("nonprincipal hard domain")
        self.C=C;self.D=[0]*self.n;self.D0=0
        for F,d in zip(self.U,self.d):
            if not d or C&F:continue
            R=frozenset(e for e in F if not ((down[e]-{e})&F))
            if len(R)>1:raise ValueError("nonmodular missing-evidence penalty")
            self.D0+=d
            if R:self.D[next(iter(R))]+=d

    def choice(self,H):
        return Choice(H,sum(self.c[e] for e in H),
                      sum(d for F,d in zip(self.U,self.d) if not H&F))

    def oracle(self,lam):
        lam=Fraction(lam)
        if lam<0:raise ValueError("lambda must be nonnegative")
        n=self.n;s,t=n,n+1
        den=lam.denominator
        w=[den*c-lam.numerator*d for c,d in zip(self.c,self.D)]
        M=1+sum(abs(v) for v in w)
        arcs=[(e,p,M) for e,P in enumerate(self.P) for p in P]+[(s,e,M) for e in self.C]
        offset=den*lam*self.D0
        for e,v in enumerate(w):
            if v>0:arcs.append((e,t,v))
            elif v<0:arcs.append((s,e,-v));offset+=v
        f,A,B=flow_extremes(n+2,arcs,s,t)
        assert f<M
        left=self.choice(A-{s,t});right=self.choice(B-{s,t})
        assert left.value(lam)==right.value(lam)==(offset+f)/den
        return left,right

    def frontier(self):
        """Return initial least gate and exact jumps (t,left,right).

        The least gate at t is left and immediately after t is right.
        The last right gate persists for every greater lambda.
        """
        L=Fraction(1+sum(abs(c) for c in self.c));cache={}
        def choose(x):
            if x not in cache:cache[x]=self.oracle(x)[0]
            return cache[x]
        initial=choose(Fraction(0));last=choose(L)
        jumps=[]
        # Explicit stack avoids recursion depth dependence; process left first.
        todo=[(Fraction(0),L,initial,last)]
        while todo:
            l,r,A,B=todo.pop()
            if A==B:continue
            assert A.gate<B.gate and A.pending>B.pending
            t=Fraction(B.cost-A.cost,A.pending-B.pending)
            assert l<=t<r
            X=choose(t)
            assert X.value(t)<=A.value(t)==B.value(t)
            if X.value(t)==A.value(t):
                assert X==A
                jumps.append((t,A,B))
            else:
                assert l<t<r and A.gate<X.gate<B.gate
                todo.append((t,r,X,B));todo.append((l,t,A,X))
        assert all(a[0]<b[0] for a,b in zip(jumps,jumps[1:]))
        assert len(jumps)+1<=len(set(range(self.n))-self.C)+1
        return initial,tuple(jumps),len(cache)

def gate_at(frontier,x):
    x=Fraction(x);initial,jumps,_=frontier;result=initial
    if x<0:raise ValueError("negative lambda")
    for t,A,B in jumps:
        if x<=t:break
        result=B
    return result
