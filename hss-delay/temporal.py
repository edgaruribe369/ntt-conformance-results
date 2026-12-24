# SPDX-License-Identifier: MIT
"""Offline reference MILPs for one delayed versus immediate outage disclosure."""
from itertools import combinations
from collections import defaultdict
import numpy as np
from scipy.optimize import milp, Bounds, LinearConstraint
from scipy.sparse import coo_matrix
from planner import future_ok

class Model:
    def __init__(self, caps):
        self.upper=list(map(float,caps)); self.integrality=[1]*len(caps)
        self.cost=[1]*len(caps); self.rows=[]; self.lower=[]; self.high=[]
    def var(self, integer=False):
        i=len(self.upper); self.upper.append(np.inf); self.integrality.append(int(integer))
        self.cost.append(0); return i
    def add(self,row,lo,hi=np.inf):
        self.rows.append(row); self.lower.append(lo); self.high.append(hi)
    def eq(self,row,a): self.add(row,a,a)
    def solve(self,limit):
        rr,cc,vv=[],[],[]
        for i,row in enumerate(self.rows):
            for k,v in row.items():
                if v: rr.append(i); cc.append(k); vv.append(v)
        matrix=coo_matrix((np.asarray(vv,dtype=float),(np.asarray(rr,dtype=int),
                       np.asarray(cc,dtype=int))),shape=(len(self.rows),len(self.upper))).tocsc()
        return milp(self.cost,integrality=self.integrality,bounds=Bounds(0,self.upper),
                    constraints=LinearConstraint(matrix,self.lower,self.high),
                    options={"mip_rel_gap":0.0,"time_limit":limit})

def scenarios(sites,f,g):
    """Maximal allowed outages, including loss of every module if possible."""
    names=sorted(set(sites))
    for deadsites in combinations(names,min(f,len(names))):
        initial=[i for i,s in enumerate(sites) if s not in deadsites]
        for deadmods in combinations(initial,min(g,len(initial))):
            yield [i for i in initial if i not in deadmods]

def attach_schedule(m,jobs,rates,survivors):
    module=defaultdict(list); slots=defaultdict(list); records=[]
    for j,(eligible,a,b,count) in enumerate(jobs):
        row={}
        for i in sorted(set(eligible)&set(survivors)):
            for t in range(a,b+1):
                if rates[i][t]<=0: continue
                y=m.var(True)
                row[y]=1; module[i].append(y); slots[i,t].append(y)
                records.append((j,i,t,y))
        m.eq(row,count)
    for (i,t),ys in slots.items():
        m.add({y:-1 for y in ys},-rates[i][t])
    return module,records

def attach_robust(m,r,sites,requirements,f,g):
    for idx,demand in requirements:
        if not demand: continue
        groups=defaultdict(list)
        for i in idx: groups[sites[i]].append(i)
        amax,bmax=min(f,len(groups)),min(g,len(idx))
        prev=None
        for group in groups.values():
            losses=[None]
            for k in range(1,min(bmax,len(group))+1):
                theta,loss=m.var(),m.var()
                excess=[m.var() for _ in group]
                for i,e in zip(group,excess): m.add({e:1,theta:1,r[i]:-1},0)
                row={loss:1,theta:-k}; row.update({e:-1 for e in excess})
                m.add(row,0); losses.append(loss)
            new=[[m.var() for _ in range(bmax+1)] for _ in range(amax+1)]
            for a in range(amax+1):
                for b in range(bmax+1):
                    for k in range(min(b,len(group))+1):
                        row={new[a][b]:1}
                        if prev is not None: row[prev[a][b-k]]=-1
                        if k: row[losses[k]]=-1
                        m.add(row,0)
                    if a:
                        row={new[a][b]:1}
                        if prev is not None: row[prev[a-1][b]]=-1
                        row.update({r[i]:-1 for i in group})
                        m.add(row,0)
            prev=new
        row={r[i]:1 for i in idx}
        if prev is not None: row[prev[amax][bmax]]=-1
        m.add(row,demand)

def validate_assignment(x,initial,h,sites,jobs,rates,requirements,f,g,surv,records,z,delayed):
    early=[0]*len(x); job=[0]*len(jobs); slot=defaultdict(int)
    for j,i,t,y in records:
        amount=int(round(z[y]))
        assert amount>=0 and i in surv and i in jobs[j][0] and jobs[j][1]<=t<=jobs[j][2]
        early[i]+=amount; job[j]+=amount; slot[i,t]+=amount
    assert job==[count for _,_,_,count in jobs]
    assert all(v<=rates[i][t] for (i,t),v in slot.items())
    residual=[b+h*a-y for b,a,y in zip(initial,x,early)]
    assert min(residual)>=0
    if delayed:
        assert future_ok(residual,sites,requirements,f,g)
    else:
        assert all(sum(residual[i] for i in idx if i in surv)>=d for idx,d in requirements)
    return dict(early=early,residual=residual)

def solve(initial,caps,h,sites,jobs,rates,requirements,f,g,delayed=True,limit=40):
    n=len(sites); m=Model(caps); recordsets=[]
    if delayed:
        module,records=attach_schedule(m,jobs,rates,list(range(n)))
        r=[m.var(True) for _ in range(n)]
        for i in range(n):
            row={r[i]:1,i:-h}; row.update({y:1 for y in module[i]})
            m.eq(row,initial[i])
        attach_robust(m,r,sites,requirements,f,g)
        recordsets.append((list(range(n)),records))
    else:
        for surv in scenarios(sites,f,g):
            module,records=attach_schedule(m,jobs,rates,surv)
            for i in surv:
                row={i:h}; row.update({y:-1 for y in module[i]})
                m.add(row,-initial[i])
            for idx,d in requirements:
                ids=set(idx)&set(surv); row={i:h for i in ids}
                row.update({y:-1 for i in ids for y in module[i]})
                m.add(row,d-sum(initial[i] for i in ids))
            recordsets.append((surv,records))
    result=m.solve(limit)
    size=(len(m.upper),len(m.rows))
    if result.status==2: return None,size
    if result.status!=0 or result.x is None or getattr(result,"mip_gap",0)>1e-7:
        raise RuntimeError("no optimality certificate: "+result.message)
    x=[int(round(q)) for q in result.x[:n]]
    assert all(0<=a<=c for a,c in zip(x,caps))
    plan=[validate_assignment(x,initial,h,sites,jobs,rates,requirements,f,g,surv,records,result.x,delayed)
          for surv,records in recordsets]
    return {"x":x,"scenarios":plan},size
