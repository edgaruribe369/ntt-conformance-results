# SPDX-License-Identifier: MIT
"""Direct, independent privacy LPs in all row/action probabilities."""
from itertools import permutations
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import lil_matrix

def direct(rows,e,targets=None):
    a=np.asarray(rows,dtype=int); n,m=a.shape
    size=n*m+1
    pairs=list(permutations(range(n),2))
    u=lil_matrix((len(pairs)*m+n,size)); b=np.zeros(u.shape[0])
    k=0
    for i,h in pairs:
        for j in range(m):
            u[k,i*m+j]=1; u[k,h*m+j]=-e; k+=1
    for i in range(n):
        u[k,i*m:(i+1)*m]=-a[i]
        if targets is None:u[k,-1]=1
        else:b[k]=-targets[i]
        k+=1
    eq=lil_matrix((n,size))
    for i in range(n):eq[i,i*m:(i+1)*m]=1
    c=np.zeros(size); c[-1]=-1 if targets is None else 0
    result=linprog(c,A_ub=u.tocsr(),b_ub=b,A_eq=eq.tocsr(),
        b_eq=np.ones(n),bounds=[(0,1)]*size,method="highs")
    if result.status==2:return None
    if not result.success:raise RuntimeError(result.message)
    return result.x[-1] if targets is None else result.x[:-1].reshape(n,m)

def observable(rows,e,delta):
    """Exact finite LP for transcript (selected action, eligibility bit).

    Append an always rejected explicit abort. Objective is worst-case success.
    With fixed deterministic eligibility in each row, the positive part over
    transcript symbols reduces to one slack per ordered pair and action.
    """
    a=np.asarray(rows,dtype=int)
    a=np.column_stack((a,np.zeros(len(a),dtype=int)))
    n,m=a.shape; pairs=list(permutations(range(n),2)); p=len(pairs)
    size=n*m+1+p*m; s=n*m
    u=lil_matrix((p*(m+1)+n,size)); b=np.zeros(u.shape[0]); k=0
    for pidx,(i,h) in enumerate(pairs):
        for j in range(m):
            u[k,i*m+j]=1
            if a[i,j]==a[h,j]:u[k,h*m+j]=-e
            u[k,s+1+pidx*m+j]=-1; k+=1
        u[k,s+1+pidx*m:s+1+(pidx+1)*m]=1;b[k]=delta;k+=1
    for i in range(n):
        u[k,i*m:(i+1)*m]=-a[i];u[k,s]=1;k+=1
    eq=lil_matrix((n,size))
    for i in range(n):eq[i,i*m:(i+1)*m]=1
    c=np.zeros(size);c[s]=-1
    r=linprog(c,A_ub=u.tocsr(),b_ub=b,A_eq=eq.tocsr(),b_eq=np.ones(n),
              bounds=(0,1),method="highs")
    if not r.success:raise RuntimeError(r.message)
    return float(r.x[s])

def observable_upper(rows,i,delta):
    """Fractional distinguishing-cover bound for successful noncommon labels."""
    a=np.asarray(rows,dtype=int); n,m=a.shape
    common=a.all(axis=0)
    if common.any():return 1.
    selected=np.where(a[i])[0]
    if not len(selected):return 0.
    d=(1-a[:,selected]).T
    r=linprog(np.ones(n),A_ub=-d,b_ub=-np.ones(len(selected)),
              bounds=(0,None),method="highs")
    if not r.success:raise RuntimeError(r.message)
    return min(1.,delta*r.fun)
