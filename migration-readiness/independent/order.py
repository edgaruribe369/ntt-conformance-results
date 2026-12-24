# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact robust rollout precedence under explicit finite stage contracts.

A model only, not a production deployment tool. Every dependency matrix cell
supplied as forbidden (including unknown/untested cells) must never coexist.
Each event has an externally visible, atomic stage commit. Added precedence
means the predecessor completes before the successor starts. No rollback or
optional stages; no shared finite execution resource. All stages traversed.
"""
from dataclasses import dataclass
from functools import lru_cache


@dataclass(frozen=True)
class Result:
    edges: tuple
    critical_path: int
    explored: int
    infeasible: bool = False


class Rollout:
    def __init__(self, stages, forbidden, base=(), durations=None):
        self.stages = tuple(stages)
        if not self.stages or any(type(x) is not int or x < 1 for x in stages):
            raise ValueError('stages must contain positive integer stage counts')
        self.events = tuple((i, a) for i, m in enumerate(stages) for a in range(1, m))
        self.event_id = {e: n for n, e in enumerate(self.events)}
        self.n = len(self.events)
        self.weights = tuple(1 for _ in self.events) if durations is None else tuple(durations)
        if len(self.weights) != self.n or any(type(w) is not int or w <= 0 for w in self.weights):
            raise ValueError('positive integer event durations required')
        self.forbidden = tuple(sorted(set(forbidden)))
        for i,a,j,b in self.forbidden:
            if not (0<=i<j<len(self.stages) and 0<=a<stages[i] and 0<=b<stages[j]):
                raise ValueError('forbidden cells require i<j and valid stages')
        mandatory = [((i,a),(i,a+1)) for i,m in enumerate(stages) for a in range(1,m-1)]
        mandatory.extend(base)
        self.base = tuple(sorted(set(mandatory)))
        rel = tuple(0 for _ in self.events)
        for u,v in self.base:
            rel = self.add(rel, self.event_id[u], self.event_id[v])
            if rel is None: raise ValueError('mandatory precedence cycle')
        self.initial = rel
        self.clauses = tuple(self.orientations(f) for f in self.forbidden)

    def orientations(self, cell):
        i,a,j,b = cell
        # An orientation is impossible if preceding stage has no exit (final)
        # or succeeding stage has no entry (initial).
        ans = []
        if a+1<self.stages[i] and b>0:
            ans.append((self.event_id[(i,a+1)],self.event_id[(j,b)]))
        if b+1<self.stages[j] and a>0:
            ans.append((self.event_id[(j,b+1)],self.event_id[(i,a)]))
        return tuple(ans)

    def add(self, rel, u, v):
        """Add u<v to an already transitively closed strict relation."""
        if u == v or (rel[v]>>u)&1:
            return None
        if (rel[u]>>v)&1:
            return rel
        downstream=rel[v] | (1<<v)
        out=list(rel)
        for x in range(self.n):
            if x==u or (rel[x]>>u)&1:
                out[x] |= downstream
        return tuple(out)

    def good(self, rel):
        return all(any(rel[u] & (1<<v) for u,v in c) for c in self.clauses)

    @lru_cache(maxsize=4096)
    def critical(self, rel):
        """Longest weighted chain; exact earliest finish without resource limits."""
        finish=[0]*self.n
        pending=set(range(self.n))
        preds=[tuple(u for u in range(self.n) if rel[u] & (1<<v)) for v in range(self.n)]
        while pending:
            ready=[v for v in pending if not any(u in pending for u in preds[v])]
            if not ready: raise AssertionError('cycle')
            for v in ready:
                finish[v]=self.weights[v]+max((finish[u] for u in preds[v]),default=0)
            pending.difference_update(ready)
        return max(finish,default=0)

    def witness(self, rel):
        """Transitive reduction of the final precedence relation."""
        result=[]
        for u in range(self.n):
            for v in range(self.n):
                if rel[u]&(1<<v) and not any(rel[u]&(1<<w) and rel[w]&(1<<v) for w in range(self.n)):
                    result.append((self.events[u],self.events[v]))
        return tuple(result)

    def solve(self):
        """Exact minimum critical path among universally safe DAG extensions."""
        best=None
        best_value=float('inf')
        seen=set()
        explored=0
        def visit(rel):
            nonlocal best,best_value,explored
            if rel in seen:return
            seen.add(rel);explored+=1
            val=self.critical(rel)
            if val>=best_value:return
            branches=[]
            for clause in self.clauses:
                if any(rel[u]&(1<<v) for u,v in clause):continue
                possibilities=tuple({r for u,v in clause if (r:=self.add(rel,u,v)) is not None})
                if not possibilities:return
                branches.append(possibilities)
            if not branches:
                best,best_value=rel,val
                return
            choices=min(branches,key=lambda p:(len(p), min(self.critical(r) for r in p)))
            for r in sorted(choices,key=lambda p:(self.critical(p),p)):
                visit(r)
        visit(self.initial)
        if best is None:return Result((),-1,explored,True)
        return Result(self.witness(best),best_value,explored)
