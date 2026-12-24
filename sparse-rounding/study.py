# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Measurement-based receipt models with changing route eligibility and bounds."""
import csv
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from math import floor, ceil
import sys

from oracle import Model, Slot, observations, replay, solve
from rounding import actual_need, certificate, round_tree
from workloads import cases


def target(demand,routes,notice,slot,mode):
    if not demand:
        return (Q(0),)*routes
    code=int.from_bytes(sha256(repr((notice,slot)).encode()).digest()[:8],"big")
    if mode=="pair":
        first=(slot+code)%(routes-1)
        active=(first,first+1)
    else:
        count=2+(code%(routes-1))
        start=(slot+code//routes)%routes
        active=tuple((start+i)%routes for i in range(count))
    count=len(active)
    q=1+(code//(routes+1))%min(count-1,demand)
    f=Q(q,count)
    base,extra=divmod(demand-q,count)
    values=[Q(0)]*routes
    for i,j in enumerate(active):
        values[j]=base+int(i<extra)+f
    assert sum(values)==demand
    return tuple(values)


def build(case,lag,mode):
    n=len(case.routes)
    paths=[]
    table={}
    for branch,messages in zip(case.receipts,case.observations(lag)):
        current=[]
        for t,(d,notice,receipt) in enumerate(zip(case.demands,messages,branch)):
            x=target(d,n,notice,t,mode)
            current.append(Slot(d,notice,receipt,tuple(map(ceil,x)),tuple(map(floor,x))))
            key=observations(current)
            assert key not in table or table[key]==x
            table[key]=x
        paths.append(tuple(current))
    keys=sorted(table,key=len)
    ids={key:i for i,key in enumerate(keys)}
    parents=tuple(ids[key[:-1]] if len(key)>1 else -1 for key in keys)
    indexes=tuple(tuple(ids[observations(path)[:t]] for t in range(1,len(path)+1)) for path in paths)
    members=tuple(tuple(i for i in range(n) if mask>>i&1) for mask in case.masks)
    targets=tuple(table[key] for key in keys)
    zero=(0,)*len(members)
    need=actual_need(indexes,case.receipts,targets,case.masks,zero,zero,zero)
    model=Model(tuple(paths),n,members,need.capacity,need.opening,zero)
    assert replay(model,table)
    return model,keys,parents,indexes,targets


def stateless(target):
    counts=[floor(v) for v in target]
    remaining=int(sum(target))-sum(counts)
    order=sorted(range(len(target)),key=lambda i:(-(target[i]-counts[i]),i))
    for i in order[:remaining]:
        counts[i]+=1
    return tuple(counts)


def global_greedy(parents, targets):
    """Support-aware greedy, retains full-route discrepancy rather than local edges."""
    r=len(targets[0])
    states=[]
    actions=[]
    for parent,x in zip(parents,targets):
        prior=(Q(0),)*r if parent==-1 else states[parent]
        g=[floor(v) for v in x]
        q=int(sum(x))-sum(g)
        eligible=[i for i,v in enumerate(x) if v%1]
        order=sorted(eligible,key=lambda i:(-(prior[i]+x[i]-g[i]),i))
        for i in order[:q]:
            g[i]+=1
        state=tuple(e+v-n for e,v,n in zip(prior,x,g))
        assert sum(g)==sum(x)
        for k in range(1,r+1):
            assert sum(sorted(state,reverse=True)[:k])<=Q(k*(r-k),2)
        states.append(state)
        actions.append(tuple(g))
    return tuple(actions)

def add(v,w):
    return tuple(x+y for x,y in zip(v,w))


def verify(model,keys,actions,need):
    assert all(i+x<=c+y for i,c,x,y in zip(model.initial,model.capacity,need.opening,need.capacity))
    grown=Model(model.paths,model.routes,model.link_routes,
                add(model.capacity,need.capacity),add(model.initial,need.opening),model.floor)
    assert replay(grown,dict(zip(keys,actions)))


def clique_cut_bound(paths,targets,masks):
    opening=[0]*len(masks)
    capacity=[0]*len(masks)
    for path in paths:
        edges=set()
        for node in path:
            f=[i for i,x in enumerate(targets[node]) if x%1]
            edges.update(combinations(f,2))
        for j,mask in enumerate(masks):
            cut=sum(bool(mask&1<<i)!=bool(mask&1<<k) for i,k in edges)
            opening[j]=max(opening[j],cut//2)
            capacity[j]=max(capacity[j],max(0,cut-1))
    return sum(opening),sum(capacity)


def run():
    writer=csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow("case,source,topology,routes,lag,mode,nodes,integer_feasible,method,opening_exact,capacity_exact,opening_bound,capacity_bound,clique_opening,clique_capacity,touches".split(","))
    for case in cases(include_fixed=False):
        for lag in (0,2,10):
            for mode in ("pair","multi"):
                model,keys,parents,paths,targets=build(case,lag,mode)
                integer=solve(model,integer=True)
                base=(case.case_id,case.source,case.topology,len(case.routes),lag,mode,len(keys),int(integer is not None))
                clique=clique_cut_bound(paths,targets,case.masks)
                methods=("index","cut","oriented") if mode=="pair" else ("index","cut")
                for method in methods:
                    policy=round_tree(parents,targets,case.masks,strategy=method)
                    bound=certificate(paths,case.masks,policy)
                    exact=actual_need(paths,case.receipts,policy.actions,case.masks,model.capacity,model.initial,model.floor)
                    assert all(x<=y for x,y in zip(exact.opening,bound.opening))
                    assert all(x<=y for x,y in zip(exact.capacity,bound.capacity))
                    verify(model,keys,policy.actions,exact)
                    verify(model,keys,policy.actions,bound)
                    writer.writerow((*base,method,sum(exact.opening),sum(exact.capacity),
                                     sum(bound.opening),sum(bound.capacity),*clique,
                                     sum(map(len,policy.touches))))
                for method,actions in (("stateless",tuple(map(stateless,targets))),
                                       ("global",global_greedy(parents,targets))):
                    exact=actual_need(paths,case.receipts,actions,case.masks,model.capacity,model.initial,model.floor)
                    verify(model,keys,actions,exact)
                    if method=="global":
                        global_open=sum(m.bit_count()*(len(case.routes)-m.bit_count())//2
                                        for m in case.masks)
                        global_cap=sum(m.bit_count()*(len(case.routes)-m.bit_count()) for m in case.masks)
                        assert sum(exact.opening)<=global_open and sum(exact.capacity)<=global_cap
                    else:
                        global_open,global_cap="",""
                    writer.writerow((*base,method,sum(exact.opening),sum(exact.capacity),global_open,global_cap,*clique,""))


def summarize(path):
    rows=list(csv.DictReader(open(path)))
    groups=defaultdict(list)
    for row in rows:
        groups[(row["mode"],row["method"])].append(row)
    names=("opening_exact","capacity_exact","opening_bound","capacity_bound","clique_opening","clique_capacity","touches")
    for key,group in sorted(groups.items()):
        print(*key,"cases",len(group),"MILP feasible",sum(int(r["integer_feasible"]) for r in group),
              "no additions",sum(int(r["opening_exact"])+int(r["capacity_exact"])==0 for r in group))
        print("  "+" ".join(f"{n}={sum(int(r[n]) for r in group if r[n])}" for n in names))
    for source in ("chen","ireland"):
        group=[r for r in rows if r["source"]==source and r["mode"]=="multi"]
        print(source,"multiway")
        for method in ("index","cut","global","stateless"):
            g=[r for r in group if r["method"]==method]
            print(method,"opening/capacity",sum(int(r["opening_exact"]) for r in g),sum(int(r["capacity_exact"]) for r in g),
                  "capacity bound",sum(int(r["capacity_bound"]) for r in g if r["capacity_bound"]))


if __name__=="__main__":
    if len(sys.argv)==1:
        run()
    else:
        summarize(sys.argv[1])
