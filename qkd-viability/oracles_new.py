# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent physical path enumeration and dense-stock linear program."""
from collections import defaultdict
from functools import lru_cache
from math import ceil

def brute(paths,messages,cap,kinds,initial,floor=None):
    cap=tuple(cap);T=len(paths[0]);floor=(0,)*len(cap) if floor is None else tuple(floor)
    @lru_cache(None)
    def step(t,states):
        if t==T:return True
        groups=defaultdict(list)
        for i,stock in states:
            st=paths[i][t]
            key=st.demand,st.bounds(),messages[i][t]
            groups[key].append((i,tuple(min(c,v+r) for c,v,r in zip(cap,stock,st.receipt))))
        for (d,(lo,hi),_),grp in groups.items():
            for x in range(lo,hi+1):
                debit=tuple(x if k=='A' else d-x if k=='B' else d for k in kinds)
                after=tuple((i,tuple(a-b for a,b in zip(stock,debit))) for i,stock in grp)
                if all(all(v>=f for v,f in zip(s,floor)) for _,s in after) and step(t+1,after):break
            else:return False
        return True
    return step(0,tuple((i,tuple(initial)) for i in range(len(paths))))

def lp(paths,messages,base,kinds,initial,grow,minimum=True,floor=None):
    """Physical per-scenario stocks. K continuous when minimum=True, fixed zero otherwise.
    Can discard voluntarily, harmless because retaining excess is monotone.
    """
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix
    L=len(base);floor=(0,)*L if floor is None else tuple(floor); rows=[];cols=[];vals=[];rhs=[]
    bounds=[(0,None if minimum else 0)]
    choices={}
    def v(a):
        i=len(bounds);bounds.append(a);return i
    def row(a,b):
        i=len(rhs);rhs.append(b)
        for j,t in a:rows.append(i);cols.append(j);vals.append(t)
    for path,msgs in zip(paths,messages):
        history=();prev=[None]*L
        for st,msg in zip(path,msgs):
            l,u=st.bounds();d=st.demand
            history+=((d,l,u,msg),)
            if history not in choices:choices[history]=v((l,u))
            x=choices[history];new=[]
            for b,k,r,p,s0,f in zip(base,kinds,st.receipt,prev,initial,floor):
                s=v((f,None));new.append(s)
                z=1 if k=='A' else -1 if k=='B' else 0
                offset=0 if k=='A' else d
                row([(s,1),(x,z),(0,-1)],b-offset)
                if p is None:
                    row([(s,1),(x,z),(0,-int(grow))],s0+r-offset)
                else:
                    row([(s,1),(x,z),(p,-1)],r-offset)
            prev=new
    c=np.zeros(len(bounds));c[0]=1
    A=coo_matrix((vals,(rows,cols)),shape=(len(rhs),len(bounds))).tocsr()
    res=linprog(c,A_ub=A,b_ub=np.array(rhs),bounds=bounds,method="highs")
    if res.status==2:return None,None
    if not res.success:raise RuntimeError(res.message)
    return max(0,ceil(res.fun-1e-7)),float(res.fun)
