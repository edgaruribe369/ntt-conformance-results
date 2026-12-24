# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact backward viability envelopes for two-route key-count inventories."""
from dataclasses import dataclass, field
from typing import Optional

@dataclass(frozen=True)
class Step:
    demand: int
    receipt: tuple
    low: int = 0
    high: Optional[int] = None

    def bounds(self):
        return self.low, self.demand if self.high is None else self.high

def observe(paths,delay=0,quantum=1,clairvoyant=False):
    if type(delay) is not int or delay<0 or type(quantum) is not int or quantum<1:
        raise ValueError("invalid contract")
    return [[tuple(path) if clairvoyant and t==0 else
             tuple(x//quantum for x in path[t-delay].receipt) if t>=delay else None
             for t in range(len(path))] for path in paths]

@dataclass
class Node:
    parent: int
    demand: int = 0
    low: int = 0
    high: int = 0
    children: list = field(default_factory=list)
    prefixes: list = field(default_factory=list)
    parent_coord: tuple = ()
    r: tuple = ()
    A: tuple = ()
    B: tuple = ()
    C: tuple = ()
    parent_A: tuple = ()
    parent_B: tuple = ()

@dataclass
class Problem:
    nodes: list
    kinds: tuple
    paths: list
    demand_bound: int
    receipt_bound: tuple

def compile(paths,messages,kinds):
    """Compile the explicit finite scenario paths into two nested prefix trees."""
    kinds=tuple(kinds)
    if not paths or not kinds or any(k not in ("A","B","C") for k in kinds):
        raise ValueError("empty or invalid scenario/routes")
    S,L,T=len(paths),len(kinds),len(paths[0])
    if not T or len(messages)!=S:raise ValueError("invalid dimensions")
    nodes=[Node(-1,prefixes=[(-1,(0,)*L)])]
    info_keys={}; phys_keys={}; scenario_ids=[]
    max_d=0; max_r=[0]*L
    for path,msgs in zip(paths,messages):
        if len(path)!=T or len(msgs)!=T:raise ValueError("ragged horizon")
        h=0; physical=(-1,-1); ids=[]; D=0; R=[0]*L
        for st,msg in zip(path,msgs):
            d=st.demand; l,u=st.bounds(); r=tuple(st.receipt)
            if len(r)!=L or any(type(v) is not int or v<0 for v in (d,l,u,*r)) or not l<=u<=d:
                raise ValueError("invalid slot")
            old_h=h; old_p=physical[1] if h else 0
            key=(h,d,l,u,msg)
            if key not in info_keys:
                h=len(nodes);info_keys[key]=h
                nodes.append(Node(old_h,d,l,u));nodes[old_h].children.append(h)
            else:h=info_keys[key]
            pkey=(physical,h,r)
            if pkey not in phys_keys:
                p=len(nodes[h].prefixes)
                nodes[h].prefixes.append((old_p,r))
                phys_keys[pkey]=(h,p)
            physical=phys_keys[pkey];ids.append(physical)
            D+=d; R=[x+y for x,y in zip(R,r)]
        scenario_ids.append(tuple(ids)); max_d=max(max_d,D);max_r=[max(a,b) for a,b in zip(max_r,R)]
    AE=tuple(i for i,k in enumerate(kinds) if k=='A')
    BE=tuple(i for i,k in enumerate(kinds) if k=='B')
    CE=tuple(i for i,k in enumerate(kinds) if k=='C')
    for n in nodes:
        m=len(n.prefixes)
        n.A=tuple(p*L+e for p in range(m) for e in AE)
        n.B=tuple(p*L+e for p in range(m) for e in BE)
        n.C=tuple(p*L+e for p in range(m) for e in CE)
        n.r=tuple(v for _,r in n.prefixes for v in r)
        if n.parent>=0:
            n.parent_coord=tuple(p*L+e for p,_ in n.prefixes for e in range(L))
            n.parent_A=tuple(p*len(AE)+i for p,_ in n.prefixes for i in range(len(AE)))
            n.parent_B=tuple(p*len(BE)+j for p,_ in n.prefixes for j in range(len(BE)))
    return Problem(nodes,kinds,scenario_ids,max_d,tuple(max_r))

@dataclass
class Envelope:
    single: list
    pair: list
    post_single: list

@dataclass
class Result:
    feasible: bool
    policy: Optional[list] = None
    failure: Optional[tuple] = None
    envelopes: Optional[list] = None
    # exact coordinate/pair constraint visits; no comparison count claimed
    cells: int = 0

def _stocks(cap,initial,kinds):
    L=len(kinds);cap=tuple(cap)
    if initial is None:initial=cap
    else:initial=tuple(initial)
    if len(cap)!=L or len(initial)!=L or any(type(v) is not int or v<0 for v in cap+initial) or any(i>c for i,c in zip(initial,cap)):
        raise ValueError("invalid capacity/initial stock")
    return cap,initial

@dataclass
class Prepared:
    problem: Problem
    cap: tuple
    tables: list
    failure: Optional[tuple]
    cells: int
    floor: tuple

def prepare(p,cap,floor=None):
    """Compile global initial-stock envelope and local policy lookup tables.
    The virtual root has one coordinate per physical link, zero debit.
    A failure records a capacity-box contradiction at a completed node.
    """
    cap,_=_stocks(cap,None,p.kinds);L=len(cap)
    floor=(0,)*L if floor is None else tuple(floor)
    if len(floor)!=L or any(type(v) is not int or v<0 for v in floor):
        raise ValueError("invalid protected floors")
    nodes=p.nodes;tables=[None]*len(nodes);cells=0
    for h in range(len(nodes)-1,-1,-1):
        n=nodes[h]; A=n.A;B=n.B; C=n.C;d=n.demand
        M=len(n.r); na=len(A);nb=len(B)
        post=(list(floor)*(M//L) if h else [0]*M); pair=[[0]*nb for _ in range(na)]
        for ch in n.children:
            c=nodes[ch]; E=tables[ch]
            # Child receipt saturation preimage. Each child table is already known
            # nonempty in its physical box.
            pc=c.parent_coord; r=c.r
            for j,t in enumerate(E.single):
                k=pc[j];a=t-r[j]
                if a>post[k]:post[k]=a
            for ai,j in enumerate(c.A):
                k=pc[j]; ri=r[j];ci=cap[j%L]
                row=pair[c.parent_A[ai]]
                for bi,v in enumerate(c.B):
                    w=E.pair[ai][bi]; l=pc[v];rj=r[v];cj=cap[v%L]
                    a=w-ri-cj;b=w-rj-ci;q=w-ri-rj
                    if a>post[k]:post[k]=a
                    if b>post[l]:post[l]=b
                    idx=c.parent_B[bi]
                    if q>row[idx]:row[idx]=q
            cells+=len(E.single)+len(c.A)*len(c.B)
        s=post.copy()
        for i in A:s[i]+=n.low
        for j in B:s[j]+=d-n.high
        for i in C:s[i]+=d
        fail=None
        for i,t in enumerate(s):
            if t>cap[i%L] and fail is None:
                fail=("box-single",h,i,t,cap[i%L])
        for ai,i in enumerate(A):
            row=pair[ai];pa=post[i];ci=cap[i%L]
            for bi,j in enumerate(B):
                t=d+max(row[bi],pa+post[j]);row[bi]=t
                if t>ci+cap[j%L] and fail is None:
                    fail=("box-pair",h,i,j,t,ci+cap[j%L])
        cells+=M+na*nb
        tables[h]=Envelope(s,pair,post)
        if fail is not None:return Prepared(p,cap,tables,fail,cells,floor)
    return Prepared(p,cap,tables,None,cells,floor)

def query(prepared,initial=None,recover=False,retain=False):
    """Check initial stock against the L-dimensional global envelope.
    With recover=False this does not traverse the scenario tree.
    """
    p=prepared.problem; nodes=p.nodes; tables=prepared.tables
    cap,initial=_stocks(prepared.cap,initial,p.kinds);L=len(cap);cells=prepared.cells
    def fail(f):return Result(False,failure=f,envelopes=tables if retain else None,cells=cells)
    if prepared.failure is not None:return fail(prepared.failure)
    E=tables[0];root=nodes[0]
    for i,t in enumerate(E.single):
        if initial[i]<t:return fail(("initial-single",0,i,t,initial[i]))
    for ai,i in enumerate(root.A):
        for bi,j in enumerate(root.B):
            t=E.pair[ai][bi]
            if initial[i]+initial[j]<t:return fail(("initial-pair",0,i,j,t,initial[i]+initial[j]))
    def opening(n,P):
        return [min(cap[i%L],P[n.parent_coord[i]]+r) for i,r in enumerate(n.r)]
    policy=None
    if recover:
        posts=[None]*len(nodes);posts[0]=initial;policy=[None]*len(nodes)
        for h in range(1,len(nodes)):
            n=nodes[h]; stock=opening(n,posts[n.parent]); E=tables[h];d=n.demand
            x=max((n.low,*(d+E.post_single[j]-stock[j] for j in n.B)))
            upper=min((n.high,*(stock[i]-E.post_single[i] for i in n.A)))
            assert x<=upper
            policy[h]=x
            debit=[x if k=='A' else d-x if k=='B' else d for k in p.kinds]
            posts[h]=[v-debit[i%L] for i,v in enumerate(stock)]
            assert all(v>=0 for v in posts[h])
    return Result(True,policy,envelopes=tables if retain else None,cells=cells)

def solve(p,cap,initial=None,recover=False,retain=False,floor=None):
    """Prepare then check; recover=False computes feasibility only."""
    return query(prepare(p,cap,floor),initial,recover,retain)


def minimum(p,base,initial=None,grow=True,recover=False,floor=None):
    """Minimize common integer added installed capacity K.

    grow=True increases both initial inventory and cap by K (initial defaults
    to base); grow=False increases cap only, holding initial inventory fixed.
    Returns (K,result), or (None, infeasible result) if even no clipping fails.
    """
    base,start=_stocks(base,initial,p.kinds)
    def checking(K,recovery=False):
        cap=tuple(b+K for b in base)
        inv=tuple(s+K for s in start) if grow else start
        return solve(p,cap,inv,recovery,floor=floor)
    lo=-1
    hi=p.demand_bound+(max(floor,default=0) if floor is not None else 0) if grow else max((0,*(s+r-b for s,r,b in zip(start,p.receipt_bound,base))))
    top=checking(hi)
    if not top.feasible:return None,top
    while hi-lo>1:
        k=(hi+lo)//2
        if checking(k).feasible:hi=k
        else:lo=k
    return hi,checking(hi,recover)

def check_policy(paths,messages,kinds,cap,initial,p,policy,floor=None):
    """Replay every declared path, checking decision sharing and saturation."""
    cap,initial=_stocks(cap,initial,kinds)
    floor=(0,)*len(cap) if floor is None else tuple(floor)
    chosen={}
    if len(policy)!=len(p.nodes):return False
    for path,msgs,ids in zip(paths,messages,p.paths):
        history=();s=initial
        for st,msg,(h,_) in zip(path,msgs,ids):
            d=st.demand;l,u=st.bounds();x=policy[h]
            history+=((d,l,u,msg),)
            if type(x) is not int or not l<=x<=u:return False
            if history in chosen and chosen[history]!=x:return False
            chosen[history]=x
            debit=tuple(x if k=='A' else d-x if k=='B' else d for k in kinds)
            s=tuple(min(c,v+r)-z for c,v,r,z in zip(cap,s,st.receipt,debit))
            if any(v<f for v,f in zip(s,floor)):return False
    return True
