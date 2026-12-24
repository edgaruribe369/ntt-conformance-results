# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Offline audit of reachable phase tuples in a precedence contract."""
from dataclasses import dataclass
from itertools import product
from collections import defaultdict

@dataclass(frozen=True)
class Poset:
    stages: tuple
    events: tuple
    before: tuple
    after: tuple
    @classmethod
    def build(cls,stage_counts,edges=()):
        stages=tuple(stage_counts)
        events=tuple((i,k) for i,m in enumerate(stages) for k in range(1,m))
        ids={e:i for i,e in enumerate(events)};n=len(events)
        rel=[0]*n
        for i,m in enumerate(stages):
            for k in range(1,m-1):rel[ids[i,k]]|=1<<ids[i,k+1]
        for u,v in edges:rel[ids[u]]|=1<<ids[v]
        for k in range(n):
            for i in range(n):
                if rel[i]>>k&1:rel[i]|=rel[k]
        if any(rel[i]>>i&1 for i in range(n)):raise ValueError("cyclic order")
        before=tuple(sum(1<<i for i in range(n) if rel[i]>>j&1) for j in range(n))
        return cls(stages,events,before,tuple(rel))
    def entry_exit(self,scope,cell):
        if len(scope)!=len(cell) or len(set(scope))!=len(scope):raise ValueError("scope")
        ids={e:i for i,e in enumerate(self.events)}
        enters=0;exits=0
        for i,a in zip(scope,cell):
            if not 0<=a<self.stages[i]:raise ValueError("stage")
            if a>0:enters|=1<<ids[i,a]
            if a+1<self.stages[i]:exits|=1<<ids[i,a+1]
        return enters,exits
    def ideal(self,enters):
        out=enters
        for i in range(len(self.events)):
            if enters>>i&1:out|=self.before[i]
        return out
    def reachable(self,scope,cell):
        enters,exits=self.entry_exit(scope,cell)
        return not bool(self.ideal(enters)&exits)
    def order(self,ideal=None):
        n=len(self.events);out=[];current=0
        for allowed in (((1<<n)-1,) if ideal is None else (ideal,(1<<n)-1)):
            while allowed & ~current:
                i=next((i for i in range(n) if allowed>>i&1 and not (current>>i&1) and not self.before[i]&~current),None)
                if i is None:raise ValueError("not feasible prefix")
                out.append(self.events[i]);current|=1<<i
        return tuple(out)
    def witness(self,scope,cell):
        enters,exits=self.entry_exit(scope,cell);I=self.ideal(enters)
        if I&exits:return None
        return {"prefix_length":I.bit_count(),"order":self.order(I)}
    def counts(self,scope):
        return sum(self.reachable(scope,c) for c in product(*(range(self.stages[i]) for i in scope)))
    def finish(self,weights):
        finish={};ids={e:i for i,e in enumerate(self.events)}
        for e in self.order():
            i=ids[e]
            finish[e]=weights[e]+max((finish[p] for p in finish if self.before[i]>>ids[p]&1),default=0)
        return finish

def audit(poset,scopes):
    """scopes: (label, distinct component indexes, mapping cell -> PASS/HOLD/FAIL)."""
    result=[]
    for label,scope,verdicts in scopes:
        totals=defaultdict(int);first={}
        for cell in product(*(range(poset.stages[i]) for i in scope)):
            if not poset.reachable(scope,cell):continue
            verdict=verdicts.get(cell,"HOLD")
            if verdict not in ("PASS","FAIL","HOLD"):raise ValueError("invalid verdict")
            totals[verdict]+=1
            if verdict!="PASS" and verdict not in first:
                first[verdict]={"cell":cell,**poset.witness(scope,cell)}
        result.append({"label":label,"scope":scope,"pass":totals["PASS"],"fail":totals["FAIL"],"hold":totals["HOLD"],"witnesses":first})
    return result
