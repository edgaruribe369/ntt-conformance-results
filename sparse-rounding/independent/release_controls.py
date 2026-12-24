# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Compare publication implementation with direct exact physical controls."""
from fractions import Fraction as Q
from itertools import combinations
from random import Random
from math import ceil
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from rounding import round_tree, certificate, actual_need, orient_indegree_one
from pairwise_controls import direct_budget,make_rational, connected_members
from inventory import integer_sizing, physical_replay


def run_trial(rng, strategy, routes, graph):
    # One root of length 3, then three branch-specific continuations.
    parents=[-1,0,1]
    paths=[]
    for b in range(3):
        branch=[0,1,2]
        for k in range(6):
            parents.append(branch[-1])
            branch.append(len(parents)-1)
        paths.append(tuple(branch))
    targets=[]
    for node in range(len(parents)):
        if graph is None:
            targets.append(make_rational(rng,routes))
        else:
            i,j=graph[node] if node<len(graph) else rng.choice(graph)
            f=Q(rng.randrange(1,9),9)
            x=[Q(rng.randrange(4)) for _ in range(routes)]
            x[i]+=f
            x[j]+=1-f
            targets.append(tuple(x))
    sets=[set(rng.sample(range(routes),rng.randrange(1,routes+1))) for _ in range(6)]
    if graph is not None:
        sets.extend(list(connected_members(routes,graph)))
    masks=[sum(1<<i for i in s) for s in sets]
    policy=round_tree(parents,targets,masks,strategy=strategy)
    for node in range(len(parents)):
        action=policy.actions[node]
        target=targets[node]
        assert sum(action)==sum(target)
        assert all(x//1<=a<=ceil(x) for x,a in zip(target,action))
        state=policy.states[node]
        before={} if parents[node]<0 else policy.states[parents[node]]
        assert all(state[e]==v for e,v in before.items() if e not in policy.touches[node])
        assert all(-policy.bias<=v<1-policy.bias for v in state.values())
        z=[Q(0)]*routes
        for edge in set(state)|set(before):
            i,j=policy.orientation.get(edge,edge)
            diff=state.get(edge,0)-before.get(edge,0)
            z[i]+=diff
            z[j]-=diff
        assert z==[x-g for x,g in zip(target,action)]
    assert policy.states[0] is not policy.states[1] and policy.states[1] is not policy.states[2]
    bound=certificate(paths,masks,policy)
    for e,S in enumerate(sets):
        vals=[]
        for path in paths:
            touches=[tuple(policy.orientation.get(edge,edge) for edge in policy.touches[t]) for t in path]
            vals.append(direct_budget(touches,S,-policy.bias))
        assert bound.opening[e]==max(pair[0] for pair in vals)
        assert bound.capacity[e]==max(pair[1] for pair in vals)
    if graph is not None:
        assert all(a==0 for a in bound.opening[6:])
    receipts=[tuple(tuple(rng.randrange(0,35) for _ in sets) for t in path) for path in paths]
    floors=[rng.randrange(0,5) for _ in sets]
    initial=[]
    capacity=[]
    observed_opening=[]
    observed_capacity=[]
    for e,S in enumerate(sets):
        sizing=[]
        integer_sizing_by_scenario=[]
        for path,branch in zip(paths,receipts):
            rr=[r[e] for r in branch]
            d=[sum(targets[t][i] for i in S) for t in path]
            g=[sum(policy.actions[t][i] for i in S) for t in path]
            sizing.append(integer_sizing(rr,d,floors[e]))
            integer_sizing_by_scenario.append(integer_sizing(rr,g,floors[e]))
        p=max(t[0] for t in sizing)
        c=max(t[1] for t in sizing)
        initial.append(p)
        capacity.append(c)
        pp=max(0,max(t[0] for t in integer_sizing_by_scenario)-p)
        # Independent integer_sizing includes stock fit and returns absolute
        # min store; given initial can be larger than the min required stock.
        cc=max(0,max(t[1] for t in integer_sizing_by_scenario)-c,p+pp-c)
        observed_opening.append(pp)
        observed_capacity.append(cc)
        assert pp<=bound.opening[e] and cc<=bound.capacity[e]
        for path,branch in zip(paths,receipts):
            rr=[r[e] for r in branch]
            d=[sum(targets[t][i] for i in S) for t in path]
            g=[sum(policy.actions[t][i] for i in S) for t in path]
            physical_replay(rr,d,p,c,floors[e])
            physical_replay(rr,g,p+bound.opening[e],c+bound.capacity[e],floors[e])
            physical_replay(rr,g,p+pp,c+cc,floors[e])
    exact=actual_need(paths,receipts,policy.actions,masks,capacity,initial,floors)
    assert exact.opening==tuple(observed_opening)
    assert exact.capacity==tuple(observed_capacity)
    return len(sets),len(parents)


def main():
    rng=Random(332995)
    links=0
    nodes=0
    by_strategy={}
    for strategy in ("index","cut","oriented"):
        for rep in range(100):
            routes=rng.randrange(2,10)
            graph=None
            if strategy=="oriented":
                graph=[(rng.randrange(i),i) for i in range(1,routes)]
                if routes>=3 and rep%2:
                    choices=[e for e in combinations(range(routes),2) if e not in graph]
                    graph.append(rng.choice(choices))
            a,b=run_trial(rng,strategy,routes,graph)
            links+=a
            nodes+=b
            by_strategy[strategy]=by_strategy.get(strategy,0)+a
    # A four-vertex complete graph is not a pseudoforest.
    try:
        orient_indegree_one(tuple(combinations(range(4),2)))
    except ValueError:
        pass
    else:
        raise AssertionError("non-pseudoforest accepted")
    print("release control policy trees",300,"observation nodes",nodes,"physical memberships",links)
    print(by_strategy)
    print("all branch certificates match independent strict interval enumeration; exact resource additions replayed")


if __name__=="__main__":
    main()
