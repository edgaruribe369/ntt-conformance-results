# SPDX-License-Identifier: MIT
"""Extensive-form LP using local SciPy, no requests to any remote system."""
from itertools import product
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

RATES=(769,768,883,756,775)

def optimize(k,causal,rates=RATES):
    m=len(rates)
    supplies=np.array([[0 if i==j else r/(sum(rates)-rates[j])
                        for i,r in enumerate(rates)] for j in range(m)])
    # A node at time t either identifies the past t symbols, or an entire
    # word and time. Common capacities appear in both formulations.
    nodes={}
    for word in product(range(m),repeat=k):
        for t in range(k+1):
            key=(t,word[:t] if causal else word)
            if key not in nodes:
                nodes[key]=m+2*m*len(nodes)
    n=m+2*m*len(nodes)
    eq=[];rhs=[];le=[];cap=[]
    def limit(items,b):
        le.extend((len(cap),col,v) for col,v in items)
        cap.append(b)
    for (t,word),base in nodes.items():
        # u = available stock at burst, x = withdrawal, u-x = post stock.
        # Unused receipts can be discarded. Retaining excess is never harmful.
        prev=nodes[t-1,word[:-1] if causal else word] if t else None
        for i in range(m):
            u=base+i; x=u+m
            if t==0:
                eq.extend([(len(rhs),u,1),(len(rhs),i,-1)])
                rhs.append(0)
            else:
                limit([(u,1),(i,-1)],0)
                limit([(u,1),(prev+i,-1),(prev+i+m,1)],supplies[word[t-1],i])
            limit([(x,1),(u,-1)],0)
        eq.extend((len(rhs),base+m+i,1) for i in range(m))
        rhs.append(1)
    def matrix(entries,b):
        row,col,v=zip(*entries)
        return coo_matrix((v,(row,col)),shape=(len(b),n)).tocsr()
    A=matrix(le,cap);E=matrix(eq,rhs)
    c=np.zeros(n); c[:m]=1
    out=linprog(c,A,cap,E,rhs,method='highs',options={
        'primal_feasibility_tolerance':1.e-9,'dual_feasibility_tolerance':1.e-9})
    assert out.success,out.message
    y=out.ineqlin.marginals;z=out.eqlin.marginals
    residual=max(0,-min(out.x),np.max(A@out.x-cap),np.max(abs(E@out.x-rhs)),
                 max(y),max(A.T@y+E.T@z-c),abs(out.fun-(y@cap+z@rhs)))
    assert residual<1.e-7
    # Independently replay with physical maximal retention after each receipt.
    b=out.x[:m]
    for word in product(range(m),repeat=k):
        s=b.copy()
        for t in range(k+1):
            x=nodes[t,word[:t] if causal else word]+m
            draw=out.x[x:x+m]
            assert np.min(s-draw)>-1.e-7 and abs(sum(draw)-1)<1.e-7
            if t!=k:s=np.minimum(b,s-draw+supplies[word[t]])
    return out.fun,b,len(nodes),n,residual

if __name__=='__main__':
    import sys
    for k in range(1,int(sys.argv[1] if len(sys.argv)>1 else 3)+1):
        for causal in (False,True):
            total,b,nodes,n,res=optimize(k,causal)
            print(k,'causal' if causal else 'clairvoyant',format(total,'.15f'),
                  [round(float(x),13) for x in b],nodes,n,format(res,'.3g'),flush=True)
