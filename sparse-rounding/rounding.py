# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Deterministic dependent rounding with persistent half-open edge accounts."""
from collections import deque
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations
from math import ceil, floor


def edge_key(i, j):
    return (min(i, j), max(i, j))


def pair_update(p, i, j, state, bias, orientation):
    """Update p in place on the oriented pair and return its canonical edge."""
    edge = edge_key(i, j)
    tail, head = orientation.get(edge, edge)
    current = state.get(edge, Q(0))
    lower = -bias
    upper = 1 - bias
    negative = -min(p[tail], 1 - p[head])
    positive = min(1 - p[tail], p[head])
    candidates = [delta for delta in (negative, positive)
                  if lower <= current - delta < upper]
    assert candidates, (current, lower, upper, negative, positive)
    delta = min(candidates, key=lambda candidate: (abs(current - candidate), candidate))
    p[tail] += delta
    p[head] -= delta
    state[edge] = current - delta
    assert p[tail] in (0, 1) or p[head] in (0, 1)
    return edge


def incidence_distance(masks, routes):
    """Precompute the unweighted physical-link cut distance of route pairs."""
    return {(i,j): sum(bool(mask & (1<<i)) != bool(mask & (1<<j)) for mask in masks)
            for i,j in combinations(range(routes), 2)}


def rounded_node(allocation, inherited, *, bias=Q(1,2), orientation=None,
                 distances=None):
    """Round exact nonnegative fractional allocations; keep inherited state immutable."""
    if any(type(x) is not int and not isinstance(x, Q) for x in allocation):
        raise TypeError("use integers or Fraction")
    if any(x < 0 for x in allocation) or sum(allocation) % 1:
        raise ValueError("invalid allocation")
    if not 0 <= bias < 1:
        raise ValueError("require 0 <= bias < 1")
    orientation = {} if orientation is None else orientation
    base = [floor(x) for x in allocation]
    p = [Q(x) - b for x,b in zip(allocation,base)]
    state = dict(inherited)
    touched = []
    active = deque(i for i,v in enumerate(p) if v)
    while len(active) > 1:
        if distances is None:
            i, j = active.popleft(), active.popleft()
        else:
            i, j = min(combinations(sorted(active), 2),
                       key=lambda e: (0 if e in state else distances[e], distances[e], e))
            active.remove(i)
            active.remove(j)
        touched.append(pair_update(p,i,j,state,bias,orientation))
        if 0 < p[i] < 1:
            active.appendleft(i)
        if 0 < p[j] < 1:
            active.appendleft(j)
    assert not active and all(v in (0,1) for v in p)
    rounded = tuple(b+int(v) for b,v in zip(base,p))
    assert sum(rounded) == sum(allocation)
    return rounded,state,tuple(touched)


def pair_support_graph(targets):
    """Get the known pair-only interaction graph, or raise for multiway support."""
    edges=set()
    for x in targets:
        f=tuple(i for i,v in enumerate(x) if v%1)
        if len(f)>2:
            raise ValueError("not a pair-only policy")
        if len(f)==2:
            edges.add(edge_key(*f))
    return sorted(edges)


def orient_with_limits(edges, limits):
    """Exact capacitated edge-to-endpoint matching for head limits."""
    edges=tuple(sorted(set(edges)))
    if any(i>=j or i<0 or j>=len(limits) for i,j in edges):
        raise ValueError("edges must be canonical route-index pairs")
    if any(type(c) is not int or c<0 for c in limits):
        raise ValueError("invalid limits")
    slots={v:tuple((v,k) for k in range(min(c,sum(v in e for e in edges))))
           for v,c in enumerate(limits)}
    owner={}
    def place(edge,seen):
        for vertex in edge:
            for slot in slots[vertex]:
                if slot in seen:
                    continue
                seen.add(slot)
                if slot not in owner or place(owner[slot],seen):
                    owner[slot]=edge
                    return True
        return False
    for edge in edges:
        if not place(edge,set()):
            raise ValueError("interaction graph exceeds head limits")
    return {edge:(edge[1] if head==edge[0] else edge[0],head)
            for (head,_),edge in owner.items()}


def orient_indegree_one(edges):
    """An indegree-one orientation exists exactly for pseudoforests."""
    edges=tuple(sorted(set(edges)))
    return orient_with_limits(edges,(1,)*(max((j for _,j in edges),default=-1)+1))


@dataclass(frozen=True)
class Policy:
    actions: tuple
    states: tuple
    touches: tuple
    bias: Q
    orientation: dict


def round_tree(parents, targets, masks, *, strategy="index"):
    if not targets or len(parents)!=len(targets):
        raise ValueError("empty or inconsistent observation tree")
    routes=len(targets[0])
    if strategy not in ("index","cut","oriented"):
        raise ValueError("unknown strategy")
    orientation={}
    bias=Q(1,2)
    if strategy=="oriented":
        orientation=orient_indegree_one(pair_support_graph(targets))
        bias=Q(0)
    distances=incidence_distance(masks,routes) if strategy=="cut" else None
    actions,states,touches=[],[],[]
    for node,(parent,target) in enumerate(zip(parents,targets)):
        if not -1<=parent<node or len(target)!=routes:
            raise ValueError("invalid parent or allocation width")
        action,state,used=rounded_node(target,{} if parent==-1 else states[parent],
                                     bias=bias,orientation=orientation,distances=distances)
        actions.append(action)
        states.append(state)
        touches.append(used)
    return Policy(tuple(actions),tuple(states),tuple(touches),bias,orientation)


def strict_integer_bound(value, strict):
    """Largest nonnegative integer permitted by a weak or strict bound."""
    return max(0,ceil(value)-1 if strict else floor(value))


def edge_bound(mask, edge, orientation, bias):
    tail,head=orientation.get(edge,edge)
    in_tail=bool(mask & (1<<tail))
    in_head=bool(mask & (1<<head))
    if in_tail==in_head:
        return None
    return (bias,False) if in_tail else (1-bias,True)


@dataclass(frozen=True)
class Need:
    opening: tuple
    capacity: tuple


def certificate(paths, masks, policy):
    """First/last-touch cut bounds, with exact half-open strictness."""
    opening=[0]*len(masks)
    capacity=[0]*len(masks)
    for path in paths:
        ranges={}
        for t,node in enumerate(path):
            for edge in policy.touches[node]:
                first,_=ranges.get(edge,(t,t))
                ranges[edge]=(first,t)
        for j,mask in enumerate(masks):
            total=Q(0)
            strict=0
            events={}
            def change(time,amount,flag):
                prior,prior_flag=events.get(time,(Q(0),0))
                events[time]=(prior+amount,prior_flag+flag)
            for edge,(first,last) in ranges.items():
                bound=edge_bound(mask,edge,policy.orientation,policy.bias)
                if bound is None:
                    continue
                weight,open_endpoint=bound
                total+=weight
                strict+=int(open_endpoint)
                if first<last:
                    change(first+1,1-weight,1-int(open_endpoint))
                    change(last+1,Q(-1),-1)
                else:
                    change(last+1,-weight,-int(open_endpoint))
            prefix=strict_integer_bound(total,strict)
            opening[j]=max(opening[j],prefix)
            capacity[j]=max(capacity[j],prefix)
            for t in sorted(events):
                amount,flag=events[t]
                total+=amount
                strict+=flag
                assert total>=0 and strict>=0
                capacity[j]=max(capacity[j],strict_integer_bound(total,strict))
    return Need(tuple(opening),tuple(capacity))


def actual_need(paths, receipts, actions, masks, cap, initial, floors):
    """Exact minimum separate additions for this rounded policy."""
    start=[Q(0)]*len(masks)
    store=[Q(0)]*len(masks)
    members=[tuple(i for i in range(mask.bit_length()) if mask>>i&1) for mask in masks]
    for path,branch in zip(paths,receipts):
        for e,ids in enumerate(members):
            prefix=Q(initial[e])
            suffix=None
            for node,arrivals in zip(path,branch):
                debit=sum(actions[node][i] for i in ids)
                prefix+=arrivals[e]-debit
                suffix=(cap[e] if suffix is None else min(cap[e],suffix+arrivals[e]))-debit
                start[e]=max(start[e],floors[e]-prefix)
                store[e]=max(store[e],floors[e]-suffix)
    # Rounding callers require integral inventory; fractional sizing callers
    # get the smallest integer fit, too.
    opening=tuple(ceil(v) for v in start)
    capacity=tuple(max(ceil(v),i+a-c) for v,i,a,c in zip(store,initial,opening,cap))
    return Need(opening,capacity)
