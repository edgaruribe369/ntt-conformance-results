# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent finite-state validation for abstract monotone readiness gates.

This uses no network or cryptographic primitives. The oracle enumerates ideals
and checks local synthetic policy outcomes directly. The theorem uses only
event closure and hitting sets of excluded exit events.
"""
from itertools import product, combinations
from random import Random
import json

def closure_of(mask, closure):
    out = mask
    for e, want in enumerate(closure):
        if mask >> e & 1:
            out |= want
    return out

def phases(mask, chains):
    return tuple(sum(mask >> e & 1 for e in chain) for chain in chains)

def tuple_masks(scope, state, chains):
    enter = exit = 0
    for node, phase in zip(scope, state):
        chain = chains[node]
        if phase:
            enter |= 1 << chain[phase-1]
        if phase < len(chain):
            exit |= 1 << chain[phase]
    return enter, exit

def check_case(chains, predecessor, policy, costs):
    n = len(predecessor)
    closure = [p | (1 << i) for i, p in enumerate(predecessor)]
    for _ in range(n):
        closure = [closure_of(p, closure) for p in closure]

    # Independent oracle: direct predecessor incidence, not closure.
    ideals = []
    for mask in range(1 << n):
        if all(not(mask >> e & 1) or (mask & p == p)
               for e,p in enumerate(predecessor)):
            ideals.append((mask, phases(mask, chains)))
    ideal_map = dict(ideals)
    cost_table = {m:sum(c for i,c in enumerate(costs) if m >> i & 1)
                  for m,_ in ideals}

    # A policy cell is pass (1), fail (0), or unknown (-1).
    # Strict gates require pass; permissive bound ignores unknowns.
    # Missing cells are not generated here; assign -1 explicitly.
    reach_counts = {"tuples":0,"reachable":0,"unsafe_witnesses":0,
                    "gate_ideals":0,"strict_feasible":0,"optimistic_feasible":0}
    optima = []
    for strict in (False, True):
        bad = [(scope,{cell for cell,v in table.items() if v==0 or (strict and v==-1)})
               for scope,table in policy]
        reachable_exits = []
        for scope, cells in bad:
            direct_seen = {tuple(state[i] for i in scope) for _, state in ideals}
            for cell in cells:
                enters, exits = tuple_masks(scope, cell, chains)
                cut = closure_of(enters, closure)
                reach = not(cut & exits)
                assert reach == (cell in direct_seen)
                if reach:
                    assert tuple(ideal_map[cut][i] for i in scope) == cell
                    reachable_exits.append((exits, cut, scope, cell))

        # Oracle from actual phase cell membership only.
        unsafe = [mask for mask, state in ideals
                  if any(tuple(state[i] for i in scope) in cells
                         for scope,cells in bad)]
        # Compare direct future state oracle and hitting criterion.
        hitting_costs, oracle_costs = [], []
        witnesses = 0
        for H, _ in ideals:
            expected = not any((H & I) == H for I in unsafe)
            actual = all(H & exits for exits, *_ in reachable_exits)
            assert expected == actual
            cost = cost_table[H]
            if actual: hitting_costs.append(cost)
            if expected: oracle_costs.append(cost)
            if not expected:
                misses = [(end,cut,scope,cell) for end,cut,scope,cell in reachable_exits
                          if not(H & end)]
                end,cut,scope,cell = misses[0]
                witness = H | cut
                assert witness in ideal_map and not(witness & end)
                assert (witness & H)==H
                assert tuple(ideal_map[witness][i] for i in scope) == cell
                witnesses += 1
        optimum = min(hitting_costs, default=None)
        assert optimum == min(oracle_costs, default=None)
        optima.append(optimum)
        reach_counts['tuples'] += sum(len(c) for _,c in bad)
        reach_counts['reachable'] += len(reachable_exits)
        reach_counts['unsafe_witnesses'] += witnesses
        reach_counts['gate_ideals'] += len(ideals)
        reach_counts['strict_feasible' if strict else 'optimistic_feasible'] += int(optimum is not None)
    optimistic, strict = optima
    assert strict is None or (optimistic is not None and strict >= optimistic)
    return reach_counts, optima

def random_case(r):
    lengths = [r.randrange(1,4) for _ in range(r.randrange(2,5))]
    chains = []
    for m in lengths:
        start = sum(map(len,chains)); chains.append(tuple(range(start,start+m)))
    n = sum(lengths)
    predecessor = [0]*n
    for c in chains:
        for a,b in zip(c,c[1:]):
            predecessor[b] |= 1 << a
    # Random topological interleaving guarantees acyclic dependencies.
    queues = [list(c) for c in chains]
    topo = []
    while any(queues):
        j = r.choice([p for p,q in enumerate(queues) if q])
        topo.append(queues[j].pop(0))
    for i,a in enumerate(topo):
        for b in topo[i+1:]:
            if r.random() < .18:
                predecessor[b] |= 1 << a
    scopes = list(combinations(range(len(chains)),2))
    scopes = r.sample(scopes,r.randrange(1,min(3,len(scopes))+1))
    if len(chains)>2 and r.random()<.5:
        scopes.append(tuple(range(3)))
    if r.random()<.25:
        scopes.append((r.randrange(len(chains)),))
    def random_policy():
        policy=[]
        for scope in scopes:
            table={}
            for cell in product(*(range(len(chains[j])+1) for j in scope)):
                value=r.random()
                table[cell] = 0 if value<.12 else -1 if value<.21 else 1
            policy.append((scope, table))
        return policy
    costs = [r.randrange(1,8) for _ in range(n)]
    return chains, predecessor, random_policy(), random_policy(), costs

def main():
    chains = [(0,), (1,)]
    # Explicit final-state exclusion => impossible gate, no exclusions => empty.
    assert check_case(chains,[0,0],[((0,1),{(1,1):0})],[1,1])[-1]==[None,None]
    assert check_case(chains,[0,0],[],[1,1])[-1]==[0,0]
    # (new client, old peer) => gate must await peer.
    assert check_case(chains,[0,0],[((0,1),{(1,0):0})],[1,7])[-1]==[7,7]
    # An order precluding old/new removes that obligation.
    assert check_case(chains,[0,1],[((0,1),{(0,1):0})],[2,3])[-1]==[0,0]
    # Unknown final cell: optimistic bound zero but strict gate infeasible.
    assert check_case(chains,[0,0],[((0,1),{(1,1):-1})],[1,1])[-1]==[0,None]
    # Distinct KEX and authentication gates must not share a scalar "secure".
    r = Random(20261224)
    stats = {}
    for label in ('confidentiality','authentication'):
        stats[label] = dict(tuples=0,reachable=0,unsafe_witnesses=0,
                            gate_ideals=0,strict_feasible=0,optimistic_feasible=0)
    for _ in range(1000):
        chains, predecessors, p1, p2, costs = random_case(r)
        for label, policy in (('confidentiality',p1),('authentication',p2)):
            case,_ = check_case(chains,predecessors,policy,costs)
            for k,v in case.items():
                stats[label][k] += v
    print(json.dumps({
        "seed": 20261224,
        "random_posets": 1000,
        "explicit_controls": 5,
        "policy_labels": stats,
        "weighted_minimum_cost_comparisons": 4010,
        "model_scope": "abstract monotone event model, no deployed system tested"
    }, indent=2))

if __name__ == "__main__":
    main()
