# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact offline capacity certificates for two authorized QKD relay routes.

Only inventory counts are handled. No communication or key material is used.
"""
from dataclasses import dataclass


@dataclass(frozen=True)
class Step:
    demand: int
    receipt: tuple
    low: int = 0
    high: int | None = None

    def bounds(self):
        return self.low, self.demand if self.high is None else self.high


@dataclass(frozen=True)
class Edge:
    src: int
    dst: int
    intercept: int
    coefficient: int
    label: str


@dataclass
class Graph:
    names: list
    edges: list
    elimination: list
    info_parent: list
    info_vertex: list
    info_paths: list
    block_sizes: list
    demand_bound: int


def observe(paths, delay=0, quantum=1, clairvoyant=False):
    """Messages available at each decision; delay counts slots, quantum bins counts.

    Demand and split limits are always known and are included in the graph's
    history key. The special clairvoyant oracle reveals the whole path at t=0.
    It is a lower bound, not an operational information contract.
    """
    if type(delay) is not int or delay < 0 or type(quantum) is not int or quantum < 1:
        raise ValueError("invalid observation rule")
    return [
        [
            (tuple(path) if clairvoyant and t == 0 else
             tuple(x // quantum for x in path[t-delay].receipt) if t >= delay else None)
            for t in range(len(path))
        ]
        for path in paths
    ]


def build(paths, observations, base, kinds):
    """Compile a finite joint physical/observation-prefix tree into constraints.

    Each observation node shares a cumulative A decision. Physical prefixes
    inside it hold separate discard variables. The input specifies messages
    supplied by the declared information contract, not future availability.
    """
    if not paths or not base or len(base) != len(kinds):
        raise ValueError("invalid input dimensions")
    if any(type(b) is not int or b < 0 for b in base) or any(k not in 'ABC' or len(k) != 1 for k in kinds):
        raise ValueError("invalid capacities or link membership")
    T, L = len(paths[0]), len(base)
    if T == 0 or len(observations) != len(paths):
        raise ValueError("empty horizon or observation paths")
    names = ["anchor"]
    edges = []
    parent_info = [0]
    info_vertex = [0]
    blocks = [[0]]
    info_map, physical_map = {}, {}
    physical = [None]
    info_paths = []
    demand_bound = 0

    def vertex(name):
        v = len(names)
        names.append(name)
        return v

    def add(src, dst, intercept, coefficient, label):
        edges.append(Edge(src, dst, intercept, coefficient, label))

    for path, messages in zip(paths, observations):
        if len(path) != T or len(messages) != T:
            raise ValueError("all histories must have the same finite horizon")
        ih, ph = 0, 0
        D = 0
        R = [0] * L
        ids = []
        for t, (step, message) in enumerate(zip(path, messages)):
            lo, hi = step.bounds()
            r = tuple(step.receipt)
            if (len(r) != L or
                any(type(x) is not int or x < 0 for x in (*r, step.demand, lo, hi)) or
                not 0 <= lo <= hi <= step.demand):
                raise ValueError("invalid nonnegative integer quantities")
            old_ih, old_ph = ih, ph
            # Current demand and authorization bounds are observed before service.
            ikey = (ih, step.demand, lo, hi, message)
            if ikey not in info_map:
                ih = len(parent_info)
                info_map[ikey] = ih
                parent_info.append(old_ih)
                X = vertex(f'X[{ih}]')
                info_vertex.append(X)
                blocks.append([X])
                XP = info_vertex[old_ih]
                add(XP, X, hi, 0, f'info {ih}: split maximum')
                add(X, XP, -lo, 0, f'info {ih}: split minimum')
            else:
                ih = info_map[ikey]
                X = info_vertex[ih]
                XP = info_vertex[old_ih]
            ids.append(ih)
            old_D = D
            D += step.demand
            R = [a+b for a,b in zip(R,r)]
            pkey = (ph, ih, r)
            if pkey not in physical_map:
                ph = len(physical)
                physical_map[pkey] = ph
                Y = [vertex(f'Y[{ph},{e}]') for e in range(L)]
                blocks[ih].extend(Y)
                physical.append(Y)
                for e,(kind,b,rate,y) in enumerate(zip(kinds,base,R,Y)):
                    yp = physical[old_ph][e] if old_ph else 0
                    tag = f'physical {ph}, link {e}'
                    if kind == 'A':
                        add(XP, y, -rate, 0, tag+' opening cap')
                        add(y, X, b+rate, 1, tag+' debit')
                        add(yp, y, 0, 0, tag+' cumulative discard')
                    elif kind == 'B':
                        add(y, XP, old_D-rate, 0, tag+' opening cap')
                        add(X, y, b+rate-D, 1, tag+' debit')
                        add(y, yp, 0, 0, tag+' cumulative discard')
                    else:
                        add(0, y, old_D-rate, 0, tag+' opening cap')
                        add(y, 0, b+rate-D, 1, tag+' debit')
                        add(yp, y, 0, 0, tag+' cumulative discard')
            else:
                ph = physical_map[pkey]
        info_paths.append(ids)
        demand_bound = max(demand_bound,D)
    # Parents are allocated before children, so reverse node-ID is postorder.
    order = [v for h in reversed(range(1,len(blocks))) for v in blocks[h]]
    return Graph(names,edges,order,parent_info,info_vertex,info_paths,
                 [len(b) for b in blocks],demand_bound)


@dataclass(frozen=True)
class Term:
    cost: int
    first: int
    second: int
    edge: int


@dataclass
class SolveResult:
    policy: list | None
    proof: list | None
    pairs: int
    max_front: int


def _compact(records, handle):
    """Topologically ordered reachable path proof; final value is a closed walk."""
    todo = [handle]
    seen = set()
    while todo:
        i = todo.pop()
        if i in seen:
            continue
        seen.add(i)
        v = records[i]
        if v.edge < 0:
            todo.extend((v.first,v.second))
    ids = {v:i for i,v in enumerate(sorted(seen))}
    return [
        ('edge',records[v].edge) if records[v].edge >= 0 else
        ('join',ids[records[v].first],ids[records[v].second])
        for v in sorted(seen)
    ]


def verify_negative(graph, K, proof):
    """Verify an acyclic derivation using original graph edges only."""
    if not proof:
        raise ValueError("empty proof")
    values = []
    for op in proof:
        if op[0] == 'edge' and len(op) == 2:
            i = op[1]
            if not 0 <= i < len(graph.edges):
                raise ValueError("edge index")
            e = graph.edges[i]
            values.append((e.src,e.dst,e.intercept,e.coefficient))
        elif op[0] == 'join' and len(op) == 3:
            i,j = op[1:]
            if not 0 <= i < len(values) or not 0 <= j < len(values):
                raise ValueError("non-topological proof")
            u,v,b,a = values[i]
            p,q,c,d = values[j]
            if v != p:
                raise ValueError("incorrect path concatenation")
            values.append((u,q,b+c,a+d))
        else:
            raise ValueError("invalid operation")
    u,v,b,a = values[-1]
    if u != v or b+a*K >= 0:
        raise ValueError("not a negative closed walk")
    return b,a


def solve(graph,K):
    """Variable elimination on observation tree, with exact integer lifting.

    A feasible policy or a compact proof of a negative closed walk is returned.
    """
    if type(K) is not int or K < 0:
        raise ValueError("reserve increment must be a nonnegative integer")
    n = len(graph.names)
    incoming = [{} for _ in range(n)]
    outgoing = [{} for _ in range(n)]
    records = []

    def install(u,v,c,left=-1,right=-1,edge=-1):
        old = outgoing[u].get(v)
        if old is not None and records[old].cost <= c:
            return None
        item = len(records)
        records.append(Term(c,left,right,edge))
        outgoing[u][v] = item
        incoming[v][u] = item
        return item

    for i,e in enumerate(graph.edges):
        c = e.intercept+e.coefficient*K
        if e.src == e.dst:
            if c < 0:
                proof = [('edge',i)]
                verify_negative(graph,K,proof)
                return SolveResult(None,proof,0,0)
        else:
            install(e.src,e.dst,c,edge=i)

    saved = []
    pairs = max_front = 0
    for v in graph.elimination:
        left = list(incoming[v].items())
        right = list(outgoing[v].items())
        max_front = max(max_front,len({u for u,_ in left+right}))
        saved.append((v,[(u,records[p].cost) for u,p in left],
                        [(w,records[q].cost) for w,q in right]))
        for u,p in left:
            for w,q in right:
                pairs += 1
                s = records[p].cost+records[q].cost
                if u == w:
                    if s < 0:
                        records.append(Term(s,p,q,-1))
                        proof = _compact(records,len(records)-1)
                        verify_negative(graph,K,proof)
                        return SolveResult(None,proof,pairs,max_front)
                else:
                    install(u,w,s,p,q)
        for u,_ in left:
            del outgoing[u][v]
        for w,_ in right:
            del incoming[w][v]
        incoming[v].clear()
        outgoing[v].clear()

    # All items but the anchor are gone. Lift by integral interval bounds.
    z = [None]*n
    z[0] = 0
    for v,left,right in reversed(saved):
        ub = min((z[u]+c for u,c in left),default=None)
        lb = max((z[w]-c for w,c in right),default=None)
        assert lb is None or ub is None or lb <= ub
        z[v] = lb if lb is not None else ub if ub is not None else 0
    assert all(z[e.dst]-z[e.src] <= e.intercept+e.coefficient*K for e in graph.edges)
    policy = [0]+[
        z[graph.info_vertex[h]]-z[graph.info_vertex[graph.info_parent[h]]]
        for h in range(1,len(graph.info_parent))
    ]
    return SolveResult(policy,None,pairs,max_front)


def minimum(graph):
    """Certified minimum common capacity increment; previous infeasibility proof."""
    low,hi = 0,graph.demand_bound
    calls=pairs=0
    max_front=0
    last_bad=None

    def check(k):
        nonlocal calls,pairs,max_front
        r=solve(graph,k)
        calls += 1
        pairs += r.pairs
        max_front=max(max_front,r.max_front)
        return r

    # A negative closed walk yields a certified integer lower-bound jump.
    for _ in range(12):
        r=check(low)
        if r.policy is not None:
            return low,r.policy,last_bad,calls,pairs,max_front
        b,a=verify_negative(graph,low,r.proof)
        assert a>0
        threshold=(-b+a-1)//a
        assert low<threshold<=hi
        low=threshold
        last_bad=r.proof

    # Bisection fallback gives logarithmic calls even if many walks matter.
    while low<hi:
        mid=(low+hi)//2
        r=check(mid)
        if r.policy is not None:
            hi=mid
        else:
            low=mid+1
            last_bad=r.proof
    r=check(low)
    assert r.policy is not None
    if low:
        verify_negative(graph,low-1,last_bad)
    return low,r.policy,last_bad,calls,pairs,max_front


def simulate(paths,graph,base,kinds,K,policy):
    """Physical saturating-add replay using the shared policy; no solver states."""
    if policy is None or len(policy)!=len(graph.info_vertex):
        return False
    for path,ids in zip(paths,graph.info_paths):
        cap = [b+K for b in base]
        stock=cap[:]
        for step,h in zip(path,ids):
            stock=[min(c,s+r) for c,s,r in zip(cap,stock,step.receipt)]
            x=policy[h]
            lo,hi=step.bounds()
            if type(x) is not int or not lo<=x<=hi:
                return False
            use=[x if k=='A' else step.demand-x if k=='B' else step.demand for k in kinds]
            if any(a<b for a,b in zip(stock,use)):
                return False
            stock=[a-b for a,b in zip(stock,use)]
    return True
