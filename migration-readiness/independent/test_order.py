# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent direct-state & layer-schedule oracles; synthetic contracts only."""
from functools import lru_cache
from itertools import product, combinations
import json, random
from order import Rollout


def event_present(state, event):
    i,a=event
    return state[i]>=a


def prefixes(stages, edges):
    """Direct frontier enumeration, no reachability/disjunction logic."""
    return [s for s in product(*(range(m) for m in stages))
            if all(not event_present(s,v) or event_present(s,u) for u,v in edges)]


def state_good(s, forbidden):
    return not any(s[i]==a and s[j]==b for i,a,j,b in forbidden)


def oracle_safe(stages, edges, forbidden):
    return all(state_good(s,forbidden) for s in prefixes(stages,edges))


def unit_optimum(stages, base, forbidden):
    """Minimum number of robust synchronous layers; independent DP on stage vectors.

    Every subset of commits in a layer must itself be safe, since arbitrary
    order/delay within an unconstrained group is allowed. Each selected
    component advances at most one stage. Prior-layer base predecessors only.
    """
    start=tuple(0 for _ in stages);target=tuple(m-1 for m in stages)
    @lru_cache(None)
    def best(state):
        if not state_good(state,forbidden):return None
        if state==target:return 0
        ready=[i for i,m in enumerate(stages)
               if state[i]<m-1 and all(event_present(state,u) for u,v in base if v==(i,state[i]+1))]
        val=None
        for k in range(1,len(ready)+1):
            for batch in combinations(ready,k):
                def advance(ids):
                    return tuple(a+(i in ids) for i,a in enumerate(state))
                if any(not state_good(advance(ids),forbidden)
                       for l in range(1,k+1) for ids in combinations(batch,l)):
                    continue
                rest=best(advance(batch))
                if rest is not None and (val is None or rest+1<val):val=rest+1
        return val
    return best(start)


def weighted_optimum(stages, base, forbidden, durations):
    """Independent integer completion-time enumeration for small contracts.

    Event v starts at completion(v)-duration(v); with a candidate schedule
    retain only finish-before-start order. All reachable stage vectors then
    have to pass the explicit contract. No clause orientation used.
    """
    ev=tuple((i,a) for i,m in enumerate(stages) for a in range(1,m))
    ids={e:k for k,e in enumerate(ev)}
    if not state_good(tuple(0 for _ in stages),forbidden):return None
    if not state_good(tuple(m-1 for m in stages),forbidden):return None
    for horizon in range(max(durations,default=0),sum(durations)+1):
        for times in product(*(range(w,horizon+1) for w in durations)):
            if any(times[ids[u]]>times[ids[v]]-durations[ids[v]] for u,v in base):continue
            edges=[(u,v) for k,u in enumerate(ev) for l,v in enumerate(ev)
                   if k!=l and times[k]<=times[l]-durations[l]]
            if oracle_safe(stages,edges,forbidden):return horizon
    return None


def cells(stages):
    return [(i,a,j,b) for i in range(len(stages)) for j in range(i+1,len(stages))
            for a in range(stages[i]) for b in range(stages[j])]


def cross_edges(stages):
    ev=[(i,a) for i,m in enumerate(stages) for a in range(1,m)]
    return [(u,v) for u in ev for v in ev if u[0]!=v[0]]


def check_dag(stages, base):
    all_cells=cells(stages)
    mod=Rollout(stages,all_cells,base)
    states=prefixes(stages,mod.base)
    count=0
    for f,clause in zip(mod.forbidden,mod.clauses):
        i,a,j,b=f
        coexist=any(s[i]==a and s[j]==b for s in states)
        excluded=any(mod.initial[u]&(1<<v) for u,v in clause)
        assert coexist!=excluded,(stages,base,f,states)
        count+=1
    return count


def random_base(stages, rng):
    remaining=[m-1 for m in stages];current=[0]*len(stages);serial=[]
    while any(remaining):
        i=rng.choice([i for i,v in enumerate(remaining) if v])
        current[i]+=1;remaining[i]-=1;serial.append((i,current[i]))
    return [(u,v) for k,u in enumerate(serial) for v in serial[k+1:]
            if u[0]!=v[0] and rng.random()<0.20]


def check_solver(stages, forbidden, base=(), durations=None, weighted=False):
    model=Rollout(stages,forbidden,base,durations)
    r=model.solve()
    val=weighted_optimum(stages,model.base,forbidden,model.weights) if weighted else unit_optimum(stages,model.base,forbidden)
    assert r.infeasible==(val is None),(stages,forbidden,base,r,val)
    if not r.infeasible:
        assert r.critical_path==val,(stages,forbidden,base,r,val)
        assert oracle_safe(stages,r.edges,forbidden),(stages,forbidden,base,r)
        # Transitive reduction must imply all original mandatory edges.
        orig=prefixes(stages,model.base)
        final=prefixes(stages,r.edges)
        assert all(s in orig for s in final)
    return r


def main():
    rng=random.Random(20261224)
    dag_count=pair_count=0
    for stages in ((2,2,2),(3,3),(3,2,2),(1,2,3)):
        edges=cross_edges(stages)
        for mask in range(1<<len(edges)):
            base=[e for k,e in enumerate(edges) if mask>>k&1]
            try: count=check_dag(stages,base)
            except ValueError: continue # cycles are not rollout DAGs
            dag_count+=1;pair_count+=count
    random_dag_count=random_pair_count=0
    for _ in range(1200):
        stages=tuple(rng.randint(1,4) for _ in range(rng.randint(2,5)))
        base=random_base(stages,rng)
        random_pair_count+=check_dag(stages,base);random_dag_count+=1
    exhaustive=ex_feasible=ex_infeasible=0
    for stages in ((2,2),(2,3),(3,3)):
        cs=cells(stages)
        for mask in range(1<<len(cs)):
            fs=[f for i,f in enumerate(cs) if mask>>i&1]
            r=check_solver(stages,fs)
            exhaustive+=1
            ex_feasible+=not r.infeasible;ex_infeasible+=r.infeasible
    prop_count=prop_feasible=prop_infeasible=0
    for _ in range(1600):
        stages=tuple(rng.randint(1,4) for _ in range(rng.randint(2,5)))
        base=random_base(stages,rng)
        cs=cells(stages)
        # Many contracts are feasible: avoid forbidding the fixed endpoints in half the cases.
        if rng.random()<.70:
            cs=[c for c in cs if (c[1],c[3]) not in ((0,0),(stages[c[0]]-1,stages[c[2]]-1))]
        fs=[c for c in cs if rng.random()<rng.uniform(0,.4)]
        r=check_solver(stages,fs,base)
        prop_count+=1;prop_feasible+=not r.infeasible;prop_infeasible+=r.infeasible
    weighted_count=weighted_feasible=weighted_infeasible=0
    for _ in range(100):
        stages=rng.choice(((2,2),(3,2),(2,2,2),(3,3),(3,2,2)))
        base=random_base(stages,rng)
        cs=[c for c in cells(stages) if (c[1],c[3]) not in ((0,0),(stages[c[0]]-1,stages[c[2]]-1))]
        fs=[c for c in cs if rng.random()<.25]
        weights=tuple(rng.randint(1,3) for _ in range(sum(m-1 for m in stages)))
        r=check_solver(stages,fs,base,weights,True)
        weighted_count+=1;weighted_feasible+=not r.infeasible;weighted_infeasible+=r.infeasible
    # Structural controls.
    one=check_solver((2,2),[(0,1,1,0)])
    assert one.critical_path==2 and (((1,1),(0,1)) in one.edges)
    # Both transient mixed stages forbidden => impossible independent commits.
    assert check_solver((2,2),[(0,1,1,0),(0,0,1,1)]).infeasible
    # All three dependencies individually have a valid serial order, but jointly cycle.
    cycle=[(0,1,1,0),(1,1,2,0),(0,0,2,1)]
    assert all(not check_solver((2,2,2),[f]).infeasible for f in cycle)
    assert check_solver((2,2,2),cycle).infeasible
    # No extra precedence and independent three one-step upgrades fit one layer.
    assert check_solver((2,2,2),[]).critical_path==1
    # Initial/final incompatible cannot be fixed by ordering.
    assert check_solver((3,3),[(0,0,1,0)]).infeasible
    assert check_solver((3,3),[(0,2,1,2)]).infeasible
    # Constant stage participates in every snapshot.
    assert check_solver((1,3),[(0,0,1,1)]).infeasible
    result=dict(seed=20261224,exhaustive_dags=dag_count,exhaustive_pair_checks=pair_count,
                random_dags=random_dag_count,random_pair_checks=random_pair_count,
                exhaustive_contracts=exhaustive,exhaustive_feasible=ex_feasible,exhaustive_infeasible=ex_infeasible,
                random_contracts=prop_count,random_feasible=prop_feasible,random_infeasible=prop_infeasible,
                weighted_contracts=weighted_count,weighted_feasible=weighted_feasible,weighted_infeasible=weighted_infeasible,
                structural_controls=10)
    print(json.dumps(result,indent=2,sort_keys=True))


if __name__=='__main__':main()
