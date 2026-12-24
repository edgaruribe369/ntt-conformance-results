# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Offline fixed-schedule certificates for two already-authorized key relay paths.

Input quantities are nonnegative integral accounting units. No keys or network
calls; all operations are on synthetic or published aggregate counts.
"""
from collections import deque
from dataclasses import dataclass
from itertools import accumulate


@dataclass(frozen=True)
class Edge:
    src: int
    dst: int
    w: int
    a: int                      # coefficient of a common capacity increment
    label: str


@dataclass
class Graph:
    names: list
    edges: list
    demand: tuple


def graph(demand, base, kinds, scenarios, lower=None, upper=None):
    """A/B links are unique to a route; C links are traversed by both.

    scenarios[s][e][j] is receipt after slot j, j=0..T-2 in Python.
    Capacities are base[e] plus a single nonnegative integer parameter.
    lower/upper bound the units assigned to route A in each slot.
    """
    d = tuple(demand)
    T = len(d)
    L = len(base)
    l = (0,)*T if lower is None else tuple(lower)
    u = d if upper is None else tuple(upper)
    if (not T or not L or len(kinds) != L or not scenarios
            or not all(k in ('A','B','C') for k in kinds)
            or any(type(x) is not int or x < 0 for x in (*d, *base, *l, *u))
            or not len(l) == len(u) == T
            or any(not 0 <= a <= b <= c for a,b,c in zip(l,u,d))
            or any(len(s) != L or any(len(r) != T-1 or
                       any(type(x) is not int or x < 0 for x in r) for r in s)
                       for s in scenarios)):
        raise ValueError('invalid nonnegative integer input')
    D = list(accumulate(d, initial=0))
    names = [f'X{t}' for t in range(T+1)]
    edges = []
    def add(i,j,w,a,label):
        edges.append(Edge(i,j,w,a,label))
    for t in range(1,T+1):
        add(t-1,t,u[t-1],0,f'slot {t}: A upper')
        add(t,t-1,-l[t-1],0,f'slot {t}: A lower')
    for s, rates in enumerate(scenarios):
        for e, (g,k,b) in enumerate(zip(rates,kinds,base)):
            R = list(accumulate(g,initial=0))
            p = len(names)
            names.extend(f'{k}[{s},{e},{t}]' for t in range(1,T+1))
            for t in range(1,T+1):
                i = p+t-1
                tag = f'scenario {s}, link {e}, slot {t}'
                a = R[t-1]
                if k == 'A':
                    add(t-1,i,-a,0,tag+' opening cap')
                    add(i,t,b+a,1,tag+' debit')
                    if t>1: add(i-1,i,0,0,tag+' discard')
                    else: add(i,0,0,0,tag+' initial')
                elif k == 'B':
                    add(i,t-1,D[t-1]-a,0,tag+' opening cap')
                    add(t,i,b+a-D[t],1,tag+' debit')
                    if t>1: add(i,i-1,0,0,tag+' discard')
                    else: add(0,i,0,0,tag+' initial')
                else:
                    add(0,i,D[t-1]-a,0,tag+' opening cap')
                    add(i,0,b+a-D[t],1,tag+' debit')
                    if t>1: add(i-1,i,0,0,tag+' discard')
                    else: add(i,0,0,0,tag+' initial')
    return Graph(names,edges,d)


def cycle_from(pred, v, edges, n, w):
    """Return verified directed cycle indices (in traversal order), if negative."""
    for _ in range(n):
        if pred[v] < 0:
            return None
        v = edges[pred[v]].src
    start=v
    cyc=[]
    while True:
        p=pred[v]
        if p<0 or len(cyc)>n:
            return None
        cyc.append(p)
        v=edges[p].src
        if v==start:break
    cyc.reverse()
    if sum(w[i] for i in cyc)>=0:return None
    assert all(edges[i].dst==edges[j].src for i,j in zip(cyc,cyc[1:]+cyc[:1]))
    return cyc


def solve(g, extra):
    """Exact integer shortest potentials or independently checkable negative cycle.

    Queue relaxation is a fast path. When its depth alarm cannot certify
    a cycle we restart full Bellman--Ford, keeping worst-case polynomial work.
    """
    if type(extra) is not int or extra<0:
        raise ValueError('invalid common capacity increment')
    edges=g.edges
    n=len(g.names)
    w=[e.w+e.a*extra for e in edges]
    adj=[[] for _ in range(n)]
    for j,e in enumerate(edges):
        adj[e.src].append(j)
    z=[0]*n
    pred=[-1]*n
    depth=[0]*n
    queue=deque(range(n))
    queued=[True]*n
    scans=0
    alarm=False
    while queue and scans < n*len(edges):
        u=queue.popleft()
        queued[u]=False
        for i in adj[u]:
            e=edges[i]
            scans+=1
            val=z[u]+w[i]
            v=e.dst
            if val<z[v]:
                z[v]=val
                pred[v]=i
                depth[v]=depth[u]+1
                if depth[v]>=n:
                    c=cycle_from(pred,v,edges,n,w)
                    if c is not None:return None,c,scans
                    alarm=True
                    break
                if not queued[v]:
                    if queue and z[v]<z[queue[0]]:
                        queue.appendleft(v)
                    else:queue.append(v)
                    queued[v]=True
        if alarm:break
    if not queue and not alarm:
        assert all(z[e.dst]<=z[e.src]+w[i] for i,e in enumerate(edges))
        return [z[t+1]-z[t] for t in range(len(g.demand))],None,scans
    # Guaranteed exact fallback.
    z=[0]*n;pred=[-1]*n
    for _ in range(n):
        last=-1
        for i,e in enumerate(edges):
            scans+=1
            v=e.dst
            if z[e.src]+w[i]<z[v]:
                z[v]=z[e.src]+w[i]
                pred[v]=i
                last=v
        if last<0:
            return [z[t+1]-z[t] for t in range(len(g.demand))],None,scans
    c=cycle_from(pred,last,edges,n,w)
    assert c is not None
    return None,c,scans


def simulate(d, base, kinds, scenarios, extra, split, lower=None, upper=None):
    """Independent store replay using only physical stock changes."""
    lower=[0]*len(d) if lower is None else lower
    upper=d if upper is None else upper
    if not all(l<=x<=u for x,l,u in zip(split,lower,upper)) or len(split)!=len(d):
        return False
    for s in scenarios:
        cap=[b+extra for b in base]
        stock=cap[:]
        for t,(total,x) in enumerate(zip(d,split)):
            debit=[x if k=='A' else total-x if k=='B' else total for k in kinds]
            if any(a<b for a,b in zip(stock,debit)):
                return False
            stock=[a-b for a,b in zip(stock,debit)]
            if t<len(d)-1:
                stock=[min(c,a+r[t]) for c,a,r in zip(cap,stock,s)]
    return True


def minimum(g, method='jump'):
    """Smallest integer common increment; plan, predecessor cycle, work counters."""
    hi=sum(g.demand)
    calls=scans=0
    prev=None
    lo=0
    def probe(b):
        nonlocal calls,scans
        y,c,s=solve(g,b)
        calls+=1; scans+=s
        return y,c
    if method=='jump':
        # Certified jumps from negative cycles; use bisection if too many.
        for _ in range(24):
            val,c=probe(lo)
            if val is not None:
                return lo,val,prev,calls,scans
            w=sum(g.edges[i].w for i in c)
            a=sum(g.edges[i].a for i in c)
            assert a>0 and w+a*lo<0
            threshold=(-w+a-1)//a
            assert lo<threshold<=hi
            lo=threshold
            prev=c                      # still negative at lo-1
    elif method!='bisect':
        raise ValueError('unknown method')
    # lo is a certified lower bound; hi is trivially feasible.
    while lo<hi:
        mid=(lo+hi)//2
        y,c=probe(mid)
        if y is None:
            lo=mid+1
            prev=c
        else:hi=mid
    y,c=probe(lo)
    assert y is not None
    return lo,y,prev,calls,scans


def cycle_record(g, c):
    if c is None:return []
    return [dict(src=g.names[g.edges[i].src], dst=g.names[g.edges[i].dst],
                 intercept=g.edges[i].w, coefficient=g.edges[i].a,
                 label=g.edges[i].label) for i in c]


def report_certificate(g,answer):
    b,y,c,calls,scans=answer
    if b==0:
        assert c is None
    else:
        assert c and sum(g.edges[i].w+g.edges[i].a*(b-1) for i in c)<0
    return dict(capacity_increment=b,split=y,predecessor_cycle=cycle_record(g,c),
                calls=calls,edge_scans=scans,vertices=len(g.names),edges=len(g.edges))
