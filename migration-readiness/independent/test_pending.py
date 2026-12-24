# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exhaustive direct-DAG oracle for missing-evidence cost vs deadline."""
from itertools import product
from functools import lru_cache
from random import Random
import json
from pending import plan_pending
from test_order import prefixes,state_good,cells,cross_edges,random_base


def chain_edges(stages):
    return [((i,a),(i,a+1)) for i,m in enumerate(stages) for a in range(1,m-1)]


def longest(events, edges, weights):
    """Direct topological removal; no solver closure."""
    remaining=set(events);end={};pred={v:{u for u,w in edges if v==w} for v in events}
    while remaining:
        ready=[v for v in remaining if pred[v]<=end.keys()]
        if not ready:return None
        for v in ready:end[v]=weights[v]+max((end[p] for p in pred[v]),default=0)
        remaining.difference_update(ready)
    return max(end.values(),default=0)


@lru_cache(None)
def precompute(stages,base,durations):
    events=tuple((i,a) for i,m in enumerate(stages) for a in range(1,m))
    weights=dict(zip(events,durations))
    optional=[e for e in cross_edges(stages) if e not in base]
    base=tuple(set(base)|set(chain_edges(stages)))
    rs=[]
    for code in range(1<<len(optional)):
        edges=base+tuple(e for k,e in enumerate(optional) if code>>k&1)
        length=longest(events,edges,weights)
        if length is None:continue
        states=prefixes(stages,edges)
        reach=frozenset(f for f in cells(stages) if any(not state_good(s,(f,)) for s in states))
        rs.append((length,reach))
    return tuple(set(rs))


def compare(stages,failed,unknown,horizon,base,weights,prices):
    r=plan_pending(stages,failed,unknown,horizon,base,weights,prices)
    records=precompute(tuple(stages),tuple(sorted(base)),tuple(weights))
    expected=min(((sum(prices[c] for c in reach&set(unknown)),length)
                  for length,reach in records if length<=horizon and not reach&set(failed)),default=None)
    assert r.infeasible==(expected is None)
    if expected is not None:
        assert (r.cost,r.critical_path)==expected, (stages,failed,unknown,horizon,r,expected)
        states=prefixes(stages,r.edges)
        assert all(state_good(s,failed) for s in states)
        direct=tuple(sorted(c for c in unknown if any(not state_good(s,[c]) for s in states)))
        assert direct==r.pending
    return r


def main():
    rng=Random(284991)
    exhaustive=0;random=0;feas=0;infeas=0
    for stages in ((2,2),(2,3)):
        cs=cells(stages);weights=tuple(1 for _ in range(sum(stages)-len(stages)))
        for kind in product(range(3),repeat=len(cs)):
            fs=[c for c,t in zip(cs,kind) if t==1]
            us=[c for c,t in zip(cs,kind) if t==2]
            prices={c:1 for c in us}
            for horizon in range(1,sum(weights)+1):
                r=compare(stages,fs,us,horizon,(),weights,prices)
                exhaustive+=1;feas+=not r.infeasible;infeas+=r.infeasible
    for _ in range(600):
        stages=rng.choice(((2,2,2),(3,3),(3,2,2),(1,2,3)))
        cs=cells(stages)
        op=[rng.randrange(3) for _ in cs]
        fs=[c for c,t in zip(cs,op) if t==1 and ((c[1],c[3]) not in ((0,0),(stages[c[0]]-1,stages[c[2]]-1)) or rng.random()<.15)]
        us=[c for c,t in zip(cs,op) if t==2 and c not in fs]
        weights=tuple(rng.randint(1,3) for _ in range(sum(stages)-len(stages)))
        horizon=rng.randint(max(weights),sum(weights))
        base=random_base(stages,rng)
        prices={c:rng.randint(0,4) for c in us}
        r=compare(stages,fs,us,horizon,base,weights,prices)
        random+=1;feas+=not r.infeasible;infeas+=r.infeasible
    # Test vs parallelism tradeoff: both mixed-stage cells unknown.
    stages=(2,2);unknown=[(0,1,1,0),(0,0,1,1)]
    a=plan_pending(stages,[],unknown,1)
    b=plan_pending(stages,[],unknown,2)
    assert (a.cost,a.critical_path)==(2,1)
    assert (b.cost,b.critical_path)==(1,2)
    # Untested fixed endpoints unavoidable regardless of scheduling.
    c=plan_pending(stages,[],[(0,0,1,0),(0,1,1,1)],2)
    assert c.cost==2
    # If fixed endpoint known failed, no number of missing tests makes feasible.
    assert plan_pending(stages,[(0,0,1,0)],[],2).infeasible
    print(json.dumps(dict(seed=284991,exhaustive_contract_horizons=exhaustive,random_contract_horizons=random,feasible=feas,infeasible=infeas,structural_controls=4),indent=2,sort_keys=True))


if __name__=='__main__':main()
