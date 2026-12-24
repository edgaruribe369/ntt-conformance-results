# SPDX-License-Identifier: MIT
"""Independent full Cartesian enumeration and raw privacy-channel LP."""
from itertools import product,permutations
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import lil_matrix

def enumerate_plans(n,services,budget):
    best={}
    for w in product(*(range(len(s)) for s in services)):
        x=(1<<n)-1;c=0
        for j,s in zip(w,services):
            x&=s[j][0];c+=s[j][1]
        if c<=budget and (x not in best or c<best[x]):best[x]=c
    return best

def direct(n,services,budget,e):
    best=enumerate_plans(n,services,budget);masks=list(best)
    if not masks:return 0.
    m=len(masks);pairs=list(permutations(range(n),2));sz=n*m+1
    r=lil_matrix((len(pairs)*m+n,sz));k=0
    for i,j in pairs:
        for a in range(m):r[k,i*m+a]=1;r[k,j*m+a]=-float(e);k+=1
    for i in range(n):
        for a,x in enumerate(masks):r[k,i*m+a]=-int(x>>i&1)
        r[k,-1]=1;k+=1
    eq=lil_matrix((n,sz))
    for i in range(n):eq[i,i*m:(i+1)*m]=1
    c=np.zeros(sz);c[-1]=-1
    z=linprog(c,A_ub=r.tocsr(),b_ub=np.zeros(k),A_eq=eq.tocsr(),b_eq=np.ones(n),bounds=(0,1),method='highs')
    if not z.success:raise RuntimeError(z.message)
    return float(z.x[-1])
