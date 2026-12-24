# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Forced-core recognition and graph-cut boundary for defensive gate models."""
from collections import deque

def downsets(parents):
    P=tuple(frozenset(p) for p in parents); n=len(P)
    if any(any(not isinstance(j,int) or not 0<=j<n or j==i for j in p)
           for i,p in enumerate(P)): raise ValueError("invalid parent")
    down={}
    while len(down)<n:
        ready=[i for i,p in enumerate(P) if i not in down and p<=down.keys()]
        if not ready: raise ValueError("cyclic prerequisites")
        for i in ready: down[i]=frozenset({i}).union(*(down[j] for j in P[i]))
    return tuple(down[i] for i in range(n))

def validate_rows(rows,n):
    S=tuple(frozenset(r) for r in rows)
    if any(any(not isinstance(e,int) or not 0<=e<n for e in r) for r in S):
        raise ValueError("exit outside event set")
    return S

def core_update(core,row,down):
    """Add a newly confirmed failure; None is the infeasible sentinel."""
    if core is None or not row: return None
    return core|frozenset.intersection(*(down[e] for e in row))

def forced_core(known,down):
    C=frozenset()
    for row in known: C=core_update(C,row,down)
    return C

def reduce_row(row,down):
    return frozenset(e for e in row if not ((down[e]-{e})&row))

def feasible(H,known):
    return all(H&row for row in known)

def objective(H,unknown,cost,penalties):
    return sum(cost[e] for e in H)+sum(d for row,d in zip(unknown,penalties) if not H&row)

def mincut(node_count,arcs,source,sink):
    """Edmonds--Karp with exact nonnegative integer capacities."""
    cap=[dict() for _ in range(node_count)]
    for a,b,w in arcs:
        if w<0: raise ValueError("negative capacity")
        cap[a][b]=cap[a].get(b,0)+w
        cap[b].setdefault(a,0)
    value=0
    while True:
        prev={source:-1}; queue=deque([source])
        while queue and sink not in prev:
            a=queue.popleft()
            for b,w in cap[a].items():
                if w>0 and b not in prev: prev[b]=a;queue.append(b)
        if sink not in prev: return value,frozenset(prev)-{source}
        path=[]; b=sink
        while b!=source:
            a=prev[b];path.append((a,b));b=a
        delta=min(cap[a][b] for a,b in path);value+=delta
        for a,b in path: cap[a][b]-=delta;cap[b][a]+=delta

def recognize(parents,known,unknown,cost,penalties):
    """Return exact boundary certificate; if representable, optimum.

    Original event prices may be signed integers. Evidence penalties must be
    nonnegative integers. Nonlattice/supermodular witnesses exclude exact
    extended-value graph-cut representation, not graph cuts for an optimum
    after conditioning or alternative representations.
    """
    P=tuple(frozenset(p) for p in parents); n=len(P)
    down=downsets(P); K=validate_rows(known,n);U=validate_rows(unknown,n)
    c,d=tuple(cost),tuple(penalties)
    if len(c)!=n or len(d)!=len(U) or any(not isinstance(v,int) for v in c+d):
        raise ValueError("integer cost vectors must match dimensions")
    if any(v<0 for v in d):raise ValueError("negative evidence penalty")
    C=forced_core(K,down)
    if C is None:return {"kind":"infeasible","core":None}
    if not feasible(C,K):
        A=frozenset(range(n))
        for e in range(n):
            if e in C:continue
            B=frozenset(i for i in range(n) if e not in down[i])
            if not feasible(A&B,K):
                return {"kind":"nonlattice","core":C,"A":A,"B":B}
            A&=B
        raise AssertionError("non-principal domain lacked witness")
    reduced=[reduce_row(row,down) for row in U]
    for t,(row,penalty) in enumerate(zip(reduced,d)):
        if penalty>0 and len(row)>1 and not C&row:
            a,b=sorted(row)[:2];A,B=C|down[a],C|down[b]
            gap=(objective(A|B,U,c,d)+objective(A&B,U,c,d)
                 -objective(A,U,c,d)-objective(B,U,c,d))
            assert gap>=penalty
            return {"kind":"supermodular","core":C,"A":A,"B":B,"row":t,"gap":gap}
    weights=list(c);offset=0
    for row,penalty in zip(reduced,d):
        if penalty==0 or C&row:continue
        offset+=penalty
        if row:
            assert len(row)==1
            weights[next(iter(row))]-=penalty
    # Hard arcs mean infinite capacity in extended-value theory. For
    # minimization, the finite sentinel exceeds total finite capacity.
    M=1+sum(abs(w) for w in weights);src,snk=n,n+1
    hard=[(e,p,M) for e,ps in enumerate(P) for p in ps]
    hard += [(src,e,M) for e in C]
    soft=[]
    for e,w in enumerate(weights):
        if w<0:soft.append((src,e,-w));offset+=w
        elif w>0:soft.append((e,snk,w))
    flow,H=mincut(n+2,hard+soft,src,snk)
    assert flow<M and feasible(H,K) and all(down[e]<=H for e in H)
    return {"kind":"cut","core":C,"gate":H,"objective":offset+flow,
            "hard":hard,"soft":soft,"M":M,"offset":offset}
