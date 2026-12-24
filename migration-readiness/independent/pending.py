# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact missing-evidence plan under an asynchronous migration deadline.

This output is conditional: pending cells must be tested and approved. The
optimizer cannot declare unknown cells secure, or infer a cryptographic
property from other cells. Failures require replanning. Model times/costs only.
"""
from dataclasses import dataclass
from order import Rollout


@dataclass(frozen=True)
class EvidenceResult:
    edges: tuple
    critical_path: int
    pending: tuple
    cost: int
    explored: int
    infeasible: bool=False


def plan_pending(stages, failed, unknown, horizon, base=(), durations=None, prices=None):
    """Minimize (cost of reachable unknown cells, critical path), subject to
    excluding all known failed cells and the critical-path horizon.

    Caller explicitly supplies the complete tested dependency/matrix roster:
    every required untested cell must be in unknown, not silently omitted.
    Nonnegative integer per-cell certification costs assume separate tests.
    """
    failed=tuple(sorted(set(failed)));unknown=tuple(sorted(set(unknown)))
    if set(failed)&set(unknown):raise ValueError('FAIL and UNKNOWN must be disjoint')
    if type(horizon) is not int or horizon<0:raise ValueError('nonnegative integer horizon')
    prices={c:1 for c in unknown} if prices is None else dict(prices)
    if prices.keys()!=set(unknown) or any(type(w) is not int or w<0 for w in prices.values()):
        raise ValueError('prices must specify nonnegative integer costs for all unknown cells')
    m=Rollout(stages,failed+unknown,base,durations)
    fs=tuple(m.orientations(c) for c in failed)
    us=tuple(m.orientations(c) for c in unknown)
    weights=tuple(prices[c] for c in unknown)
    best=None;best_key=(float('inf'),float('inf'));seen=set();explored=0
    def excluded(rel,clause):
        return any(rel[u]&(1<<v) for u,v in clause)
    def next_relations(rel,clause):
        return tuple({r for u,v in clause if (r:=m.add(rel,u,v)) is not None})
    def visit(rel,pay):
        nonlocal best,best_key,explored
        node=(rel,pay)
        if node in seen:return
        seen.add(node);explored+=1
        finish=m.critical(rel)
        if finish>horizon:return
        # A paid cell denotes a deliberate claim of a reachable unknown, not
        # merely a provisional test purchase. It must stay unexcluded.
        if any(pay&(1<<k) and excluded(rel,u) for k,u in enumerate(us)):return
        cost=sum(w for k,w in enumerate(weights) if pay&(1<<k))
        key=(cost,finish)
        if key>=best_key:return
        fail_branches=[]
        for clause in fs:
            if excluded(rel,clause):continue
            choices=next_relations(rel,clause)
            if not choices:return
            fail_branches.append(choices)
        if fail_branches:
            opts=min(fail_branches,key=lambda r:(len(r),min(map(m.critical,r))))
            for r in sorted(opts,key=lambda r:(m.critical(r),r)):
                visit(r,pay)
            return
        unresolved=[(k,next_relations(rel,u)) for k,u in enumerate(us)
                    if not pay&(1<<k) and not excluded(rel,u)]
        if not unresolved:
            best=(rel,pay);best_key=key;return
        # Forced tests first; then choose larger cost to prioritize exclusions.
        k,opts=min(unresolved,key=lambda item:(len(item[1]),-weights[item[0]],item[0]))
        for r in sorted(opts,key=lambda r:(m.critical(r),r)):
            visit(r,pay)
        visit(rel,pay|(1<<k))
    visit(m.initial,0)
    if best is None:return EvidenceResult((),-1,(),-1,explored,True)
    rel,pay=best
    pending=tuple(c for k,c in enumerate(unknown) if pay&(1<<k))
    assert all(excluded(rel,clause) for clause in fs)
    assert pending==tuple(c for c,u in zip(unknown,us) if not excluded(rel,u))
    return EvidenceResult(m.witness(rel),best_key[1],pending,best_key[0],explored)
