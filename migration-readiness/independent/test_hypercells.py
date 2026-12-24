# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent direct-state checks for higher-order workflow tuples."""
from functools import lru_cache
from itertools import product,combinations
from random import Random
from hypercells import HyperRollout
from test_order import prefixes,random_base,event_present
import json

def good(state,forbidden):
    return not any(all(state[i]==a for i,a in c) for c in forbidden)

def cells(stages):
    return [tuple(zip(ids,vals)) for k in range(1,len(stages)+1)
            for ids in combinations(range(len(stages)),k)
            for vals in product(*(range(stages[i]) for i in ids))]

def optimum(stages,base,forbidden):
    @lru_cache(None)
    def visit(state):
        if not good(state,forbidden):return None
        if all(a==m-1 for a,m in zip(state,stages)):return 0
        ready=[i for i,m in enumerate(stages) if state[i]<m-1 and
               all(event_present(state,u) for u,v in base if v==(i,state[i]+1))]
        vals=[]
        for n in range(1,len(ready)+1):
            for b in combinations(ready,n):
                advance=lambda ids:tuple(a+(i in ids) for i,a in enumerate(state))
                if any(not good(advance(c),forbidden) for k in range(1,n+1) for c in combinations(b,k)):continue
                val=visit(advance(b))
                if val is not None:vals.append(1+val)
        return min(vals,default=None)
    return visit((0,)*len(stages))

def main():
    rng=Random(98745);checks=0;tests=0;feasible=0;infeasible=0
    for _ in range(500):
        stages=tuple(rng.randrange(1,4) for _ in range(rng.randint(2,5)))
        base=random_base(stages,rng)
        cs=cells(stages)
        mod=HyperRollout(stages,cs,base)
        states=prefixes(stages,mod.base)
        for c,clause in zip(mod.forbidden,mod.clauses):
            coexist=any(not good(s,(c,)) for s in states)
            excluded=any(mod.initial[u]&(1<<v) for u,v in clause)
            assert coexist!=excluded
            checks+=1
        sample=rng.sample(cs,min(rng.randrange(0,7),len(cs)))
        # More than half samples avoid intrinsically forbidden fixed endpoints
        # and singleton states to exercise feasible branching too.
        if rng.random()<.65:
            sample=[c for c in sample if len(c)>1 and any(a!=0 for i,a in c) and
                    any(a!=stages[i]-1 for i,a in c)]
        m=HyperRollout(stages,sample,base)
        result=m.solve()
        val=optimum(stages,m.base,sample)
        assert result.infeasible==(val is None)
        if val is not None:
            assert val==result.critical_path
            assert all(good(s,sample) for s in prefixes(stages,result.edges))
            feasible+=1
        else:infeasible+=1
        tests+=1
    # All-central triple forbidden. Pairwise projections can be individually
    # observed in a safe schedule, but cannot be used to infer triple safety.
    central=((0,1),(1,1),(2,1))
    res=HyperRollout((3,3,3),[central]).solve()
    assert not res.infeasible and res.critical_path==4
    # Unary stage forbidden: no ordering can omit it.
    assert HyperRollout((3,2),[((0,1),)]).solve().infeasible
    print(json.dumps(dict(seed=98745,workflow_cell_checks=checks,workflow_optimization_cases=tests,feasible=feasible,infeasible=infeasible,structural_controls=2),indent=2,sort_keys=True))
if __name__=='__main__':main()
